"""One-way decay during the final wait: a waiting qubit falls from 1 to 0 and does not go back up.

time_aware.py treats the wait as Pauli noise, which flips a qubit in both directions. Here the wait comes
right before all 17 qubits are measured in the Z basis, so T1 decay can be applied exactly on the measured
bits: a 1 becomes a 0 with probability 1 - exp(-t/T1), and a 0 stays 0. The rest of the circuit, the
parameters and the decoder are the ones of time_aware.py.

Usage:  python real_decay.py       (no connection to IQM; it reads the saved job)
Output: results/real_decay.json, results/real_decay.png
"""
import json
import numpy as np
import pymatching
import stim
import time_aware as ta


def before_readout(rounds, place, scale=None):
    """The circuit of time_aware.py without its last readout errors, and the 17 qubits in measurement order."""
    ins = list(ta.build_circuit(rounds, place, scale=scale))
    last = max(i for i, x in enumerate(ins) if x.name == "M")
    start = max(i for i in range(last) if ins[i].name == "TICK")
    out, order = stim.Circuit(), []
    for i, x in enumerate(ins):
        if i > start and x.name == "X_ERROR":
            continue
        if i > start and x.name in ("MR", "M"):
            order += [t.value for t in x.targets_copy()]
        out.append(x)
    return out, order


def sample_bits(rounds, place, wait_ns, shots, seed=9, scale=None, both_ways=False):
    """shots x measured bits. both_ways=True flips the waiting qubits like the Pauli model (for comparison)."""
    circuit, order = before_readout(rounds, place, scale)
    s = {"ro": 1, "T1": 1, **(scale or {})}
    rng = np.random.default_rng(seed)
    bits = circuit.compile_sampler(seed=seed).sample(shots)
    end = bits[:, -len(order):]                              # the 17 bits measured after the wait
    fall = np.array([1 - np.exp(-wait_ns / (ta.HW["t1"][place[q]] * s["T1"])) for q in order])
    u = rng.random(end.shape)
    end = end ^ (u < fall / 2) if both_ways else end & ~(u < fall)
    readout = np.array([ta.HW["ro"][place[q]] * s["ro"] for q in order])
    bits[:, -len(order):] = end ^ (rng.random(end.shape) < readout)
    return bits


def detectors(bits, rounds=1):
    ref = stim.Circuit.generated("surface_code:rotated_memory_z", distance=3, rounds=rounds)
    return ref.compile_m2d_converter().convert(measurements=bits, separate_observables=True)


def predict(place, wait_ns, shots=200_000, **kw):
    """(detection rate of each of the 8 detectors, logical error), one round, decoder of time_aware.py."""
    det, obs = detectors(sample_bits(1, place, wait_ns, shots, **kw))
    dem = ta.build_circuit(1, place, final_delay=wait_ns).detector_error_model(decompose_errors=True)
    pred = pymatching.Matching.from_detector_error_model(dem).decode_batch(det)
    return det.mean(axis=0), float(np.mean(np.any(pred != obs, axis=1)))


def chip_bits(path="results/iqm_raw_job_01a271c9.json"):
    """The saved job: one array of shots x 17 bits for each wait."""
    with open(path) as fh:
        job = json.load(fh)
    return [np.array([[c == "1" for c in b] for b, n in r["sorted_counts"].items() for _ in range(int(n))])
            for r in job]


def main():
    with open("results/garnet_real.json") as fh:
        real = json.load(fh)
    place, rows = ta.placements()[0], []
    for old, bits in zip(real["runs"], chip_bits()):
        det, _ = detectors(bits)
        per_shot = det.mean(axis=1)
        rate, logical = predict(place, old["delay_ns"])
        rows.append(dict(
            delay_ns=old["delay_ns"],
            chip_detection=float(per_shot.mean()), chip_detection_se=float(per_shot.std(ddof=1) / len(det) ** 0.5),
            both_ways_detection=old["model_detection_rate_mean"], one_way_detection=float(rate.mean()),
            chip_per_detector=det.mean(axis=0).round(4).tolist(), one_way_per_detector=rate.round(4).tolist(),
            chip_logical=old["logical_error"], chip_logical_se=old["logical_error_se"],
            both_ways_logical=old["model_logical_error"], one_way_logical=logical))
        r = rows[-1]
        print(f"wait {r['delay_ns'] / 1000:.0f} us | detections: chip {100 * r['chip_detection']:.2f} +/- "
              f"{100 * r['chip_detection_se']:.2f} %  both ways {100 * r['both_ways_detection']:.2f} %  one way "
              f"{100 * r['one_way_detection']:.2f} % | logical: chip {100 * r['chip_logical']:.2f} %  both ways "
              f"{100 * r['both_ways_logical']:.2f} %  one way {100 * r['one_way_logical']:.2f} %")
    with open("results/real_decay.json", "w") as fh:
        json.dump(dict(job_id=real["job_id"], model_shots=200_000, runs=rows), fh, indent=1)
    draw(rows)


def draw(rows, path="results/real_decay.png"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    BLUE, ORANGE, GRAY, INK, MUTED, GRID = "#257de0", "#f47230", "#8a919c", "#1f2328", "#5a606b", "#d5d9df"
    x = [r["delay_ns"] / 1000 for r in rows]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.4), dpi=200)
    for ax, key, title in zip(axes, ("detection", "logical"), ("Stabilizer detection rate", "Logical error after decoding")):
        get = lambda name: [100 * r[name] for r in rows]  # noqa: E731
        ax.plot(x, get(f"both_ways_{key}"), color=GRAY, lw=2, ls=(0, (4, 2)), label="model, flips both ways (published)")
        ax.plot(x, get(f"one_way_{key}"), color=BLUE, lw=2, label="model, only falls from 1 to 0")
        ax.errorbar(x, get(f"chip_{key}"), yerr=get(f"chip_{key}_se"), fmt="o", ms=8, color=ORANGE, mec="white",
                    mew=1.5, capsize=3, label="real IQM Garnet")
        ax.set_title(title, fontsize=11, color=INK, loc="left")
        ax.set_xlabel("extra wait before measurement (us)", color=MUTED)
        ax.set_ylabel("%", color=MUTED)
        ax.set_ylim(bottom=0)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.spines["left"].set_color(GRID); ax.spines["bottom"].set_color(GRID)
        ax.tick_params(colors=MUTED); ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
    axes[0].set_ylim(0, 25)
    axes[0].legend(frameon=False, fontsize=9, loc="upper left")
    fig.suptitle("Surface-17, one round: one-way decay closes most of the detection gap, not the logical error gap",
                 fontsize=11, color=INK)
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight", facecolor="white")
    print("saved", path)


if __name__ == "__main__":
    main()
