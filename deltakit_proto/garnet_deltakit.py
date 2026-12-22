"""Surface-17 on IQM Garnet inside Deltakit: uniform vs per-qubit noise, checked against real hardware.

Usage:
    python garnet_deltakit.py            # all experiments, writes results/ (about 10 s)
    python garnet_deltakit.py --quick    # fewer shots

What it does:
  1. Builds the native Surface-17 circuit (H, CZ, reset, measure) that ran on
     IQM Garnet and converts it to a Deltakit Circuit.
  2. Adds noise with Deltakit's QPU, using either
       - PhysicalNoise (Deltakit today: one value for the whole chip, here the
         chip average), or
       - CalibratedPhysicalNoise (this prototype: per-qubit and per-coupler
         values from garnet_calibration.json).
  3. Logical error per round for the 4 ways Surface-17 fits on Garnet.
  4. The real hardware run (job 01a271c9, one round, 0/2/5 us of extra wait
     before the final measurement): predictions of both models, and both
     models used as the decoder for the real data.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pymatching
import stim
import deltakit_stim
from deltakit.circuit import Circuit, GateLayer, NoiseLayer
from deltakit.circuit.gates import CZ, H, MRZ, MZ, RZ
from deltakit.explorer.qpu import QPU, NativeGateSetAndTimes, PhysicalNoise

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v2"))
sys.path.insert(0, str(HERE))
from native_circuit import native_moments  # noqa: E402
from calibrated_noise import CalibratedPhysicalNoise, _idle_pauli_probabilities  # noqa: E402

CAL = json.loads((HERE / "garnet_calibration.json").read_text())
GT = CAL["gate_times"]
GATE_TIMES = {H: GT["one_qubit"], CZ: GT["two_qubit"], MZ: GT["measurement"],
              MRZ: GT["measurement"], RZ: GT["reset"]}
NATIVE = NativeGateSetAndTimes(
    one_qubit_gates={H: GT["one_qubit"]},
    two_qubit_gates={CZ: GT["two_qubit"]},
    reset_gates={RZ: GT["reset"]},
    measurement_gates={MZ: GT["measurement"], MRZ: GT["measurement"]},
)
RAW = HERE.parent / "v2" / "results" / "iqm_raw_job_01a271c9.json"
WAITS = [0.0, 2e-6, 5e-6]
HARDWARE_JOB = "01a271c9-2936-7343-b72e-4907523920a5"


# ------------------------------------------------------------------ circuits
def noiseless_native_circuit(rounds: int) -> stim.Circuit:
    """The native gate sequence (no noise), one TICK per layer, coordinates dropped.

    On the chip all 17 qubits are measured together at the end. Deltakit splits the
    measurement into two layers if there are detectors in between, so the last layer is
    written as one ``M`` followed by its detectors.
    """
    c = stim.Circuit()
    for mom in native_moments(rounds):
        if any(name == "M" for name, _ in mom):
            _append_final_measurement(c, mom)
        else:
            for name, qs in mom:
                if name == "ANN":
                    if qs.name != "QUBIT_COORDS":
                        c.append(qs)
                else:
                    c.append(name, list(qs))
        c.append("TICK")
    return c


def _append_final_measurement(c: stim.Circuit, mom) -> None:
    measured = [q for name, qs in mom if name in ("MR", "M") for q in qs]
    c.append("M", measured)
    done = 0
    for name, qs in mom:
        if name in ("MR", "M"):
            done += len(qs)
        elif name == "ANN" and qs.name != "QUBIT_COORDS":
            shift = len(measured) - done  # measurements that now come before this annotation
            c.append(qs.name, [stim.target_rec(t.value - shift) for t in qs.targets_copy()], qs.gate_args_copy())


def placement(i: int) -> dict[int, str]:
    return {int(k): v for k, v in CAL["surface17_placements"][i].items()}


def models(place: dict[int, str]) -> dict[str, object]:
    """Deltakit's uniform PhysicalNoise (chip average) and the per-qubit CalibratedPhysicalNoise."""
    used = list(place.values())
    mean = lambda key: float(np.mean([CAL[key][q] for q in used]))  # noqa: E731
    used_pairs = [v for k, v in CAL["p_2_qubit_gate_error"].items()
                  if set(k.split("-")) <= set(used)]
    uniform = PhysicalNoise(t1=mean("t1"), t2=mean("t2"), p_1_qubit_gate_error=mean("p_1_qubit_gate_error"),
                            p_2_qubit_gate_error=float(np.mean(used_pairs)),
                            p_readout_flip=mean("p_readout_flip"))
    calibrated = CalibratedPhysicalNoise.from_calibration(
        CAL, qubit_map=place, gate_times=GATE_TIMES, decay_during_gates=True)
    calibrated_no_gate_decay = CalibratedPhysicalNoise.from_calibration(CAL, qubit_map=place)
    return {"uniform PhysicalNoise (chip average)": uniform,
            "CalibratedPhysicalNoise (per qubit)": calibrated_no_gate_decay,
            "CalibratedPhysicalNoise + decay during gates": calibrated}


def noisy_stim(model, rounds: int, final_wait: float = 0.0) -> stim.Circuit:
    circ = Circuit.from_stim_circuit(deltakit_stim.Circuit(str(noiseless_native_circuit(rounds))))
    noisy = QPU(circ.qubits, NATIVE, model).add_noise_to_circuit(circ)
    if final_wait > 0:
        noisy = _insert_wait_before_final_measurement(noisy, model, final_wait)
    return stim.Circuit(str(noisy.as_stim_circuit()))


def _insert_wait_before_final_measurement(circ: Circuit, model, wait: float) -> Circuit:
    """Explicit delay: every qubit idles for ``wait`` seconds before the last MZ layer."""
    layers = list(circ.layers)
    idx = max(i for i, layer in enumerate(layers)
              if isinstance(layer, GateLayer) and any(isinstance(g, MZ) for g in layer.gates))
    if isinstance(model, CalibratedPhysicalNoise):
        chans = [model.idle_pauli_channel(q, wait) for q in sorted(circ.qubits, key=lambda q: q.unique_identifier)]
    else:  # PhysicalNoise: same formula with its single T1/T2
        from deltakit.circuit.noise_channels import PauliChannel1
        chans = [PauliChannel1(q, *_idle_pauli_probabilities(wait, model.t1, model.t2))
                 for q in sorted(circ.qubits, key=lambda q: q.unique_identifier)]
    layers.insert(idx, NoiseLayer(chans))
    return Circuit(layers, circ.iterations)


# ------------------------------------------------------------------ simulation
def logical_error(circ: stim.Circuit, shots: int, seed: int = 7) -> tuple[float, float]:
    m = pymatching.Matching.from_detector_error_model(circ.detector_error_model(decompose_errors=True))
    det, obs = circ.compile_detector_sampler(seed=seed).sample(shots, separate_observables=True)
    p = float(np.mean(np.any(m.decode_batch(det) != obs, axis=1)))
    return p, float(np.sqrt(p * (1 - p) / shots))


def per_round(p: float, r: int) -> float:
    x = max(0.0, 1 - 2 * p)
    return 0.5 * (1 - x ** (1 / r))


def hardware_detectors(wait_index: int):
    data = json.loads(RAW.read_text())[wait_index]
    rows = []
    for bits, c in data["sorted_counts"].items():
        rows += [[ch == "1" for ch in bits]] * int(c)
    meas = np.array(rows, dtype=bool)
    ref = stim.Circuit.generated("surface_code:rotated_memory_z", distance=3, rounds=1)
    return ref.compile_m2d_converter().convert(measurements=meas, separate_observables=True)


# ------------------------------------------------------------------ experiments
def placements_experiment(rounds: int, shots: int) -> list[dict]:
    rows = []
    for i in range(len(CAL["surface17_placements"])):
        for name, model in models(placement(i)).items():
            p, se = logical_error(noisy_stim(model, rounds), shots)
            rows.append(dict(placement=i, model=name, rounds=rounds, logical_error=p, se=se,
                             per_round=per_round(p, rounds), per_round_se=se / rounds))
            print(f"placement {i} | {name:46s} | per round {100 * per_round(p, rounds):.2f} %")
    return rows


def hardware_experiment(shots: int) -> list[dict]:
    rows = []
    place = placement(0)
    for k, wait in enumerate(WAITS):
        det, obs = hardware_detectors(k)
        hw_raw = float(np.mean(obs))
        for name, model in models(place).items():
            circ = noisy_stim(model, 1, wait)
            pred, pred_se = logical_error(circ, shots, seed=11)
            m = pymatching.Matching.from_detector_error_model(circ.detector_error_model(decompose_errors=True))
            hw = float(np.mean(np.any(m.decode_batch(det) != obs, axis=1)))
            rows.append(dict(wait_us=wait * 1e6, model=name, predicted=pred, predicted_se=pred_se,
                             hardware_decoded_with_model=hw,
                             hardware_se=float(np.sqrt(hw * (1 - hw) / len(obs))),
                             hardware_undecoded=hw_raw, shots_hardware=int(len(obs))))
            print(f"wait {wait * 1e6:.0f} us | {name:46s} | predicted {100 * pred:5.2f} % | "
                  f"real chip decoded with this model {100 * hw:5.2f} %")
    return rows


def draw(place_rows, hw_rows, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = list(dict.fromkeys(r["model"] for r in place_rows))
    colors = {names[0]: "#8a8f98", names[1]: "#1f77d4", names[2]: "#0f9d7a"}
    fig, (a, b) = plt.subplots(1, 2, figsize=(13.5, 5.2))
    width = 0.27
    for j, name in enumerate(names):
        rr = [r for r in place_rows if r["model"] == name]
        x = np.arange(len(rr)) + (j - 1) * width
        a.bar(x, [100 * r["per_round"] for r in rr], width, yerr=[100 * r["per_round_se"] for r in rr],
              color=colors[name], label=name, capsize=3)
    a.set_xticks(range(4), [f"placement {i}" for i in range(4)])
    a.set_ylabel("logical error per round (%)")
    a.set_title(f"Where Surface-17 sits on Garnet ({place_rows[0]['rounds']} rounds)", loc="left")
    hi = max(100 * (r["per_round"] + r["per_round_se"]) for r in place_rows)
    a.set_ylim(0, 1.3 * hi)  # bars start at zero; headroom for the legend
    a.legend(frameon=False, fontsize=9, loc="upper left")

    waits = sorted({r["wait_us"] for r in hw_rows})
    real = [next(r for r in hw_rows if r["wait_us"] == w and r["model"] == names[2]) for w in waits]
    b.errorbar(waits, [100 * r["hardware_decoded_with_model"] for r in real],
               yerr=[100 * r["hardware_se"] for r in real], fmt="o", color="#f26b21", ms=9, capsize=4,
               label=f"real IQM Garnet (job {HARDWARE_JOB[:8]})", zorder=5)
    for name in names:
        rr = [next(r for r in hw_rows if r["wait_us"] == w and r["model"] == name) for w in waits]
        b.plot(waits, [100 * r["predicted"] for r in rr], "-", lw=2.5, color=colors[name], label=f"{name}")
    b.set_xlabel("extra wait before final measurement (µs)")
    b.set_ylabel("logical error (%)")
    b.set_title("One round on the real chip vs Deltakit predictions", loc="left")
    b.legend(frameon=False, fontsize=9, loc="upper left")
    for ax in (a, b):
        ax.grid(alpha=0.3)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    print("saved", path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    shots = 50_000 if args.quick else 400_000
    out = HERE / "results"
    out.mkdir(exist_ok=True)
    place_rows = placements_experiment(rounds=3, shots=shots)
    hw_rows = hardware_experiment(shots=shots)
    (out / "deltakit_garnet.json").write_text(json.dumps(
        dict(calibration_source=CAL["source"], shots_per_simulation=shots,
             placements=place_rows, hardware=hw_rows), indent=1) + "\n")
    draw(place_rows, hw_rows, out / "deltakit_garnet.png")


if __name__ == "__main__":
    main()
