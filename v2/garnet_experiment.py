"""Surface-17 on IQM Garnet: one syndrome round, measured, decoded, and compared
with the time-aware model of time_aware.py.

What it runs
  The d=3 memory-Z circuit with ONE round of stabilizer measurement. All 17
  qubits are measured once, at the end, so no mid-circuit measurement is
  needed. Three versions are sent: with 0, 2 and 5 microseconds of extra
  waiting before the final measurement. If the model "knows the time", it must
  predict how much the error grows with the wait.

What it reports, for each wait
  - detection rate of the 8 Z-type detectors (how often a stabilizer fires),
  - logical error after decoding with PyMatching,
  - the same two numbers predicted by the model, before seeing the data.

Modes
  python garnet_experiment.py --fake            IQM's Garnet simulator, no account needed
  python garnet_experiment.py --real            the real IQM Garnet (needs IQM_TOKEN)
  python garnet_experiment.py --job JOB_ID      fetch a job that was already sent
Options
  --shots 2000          shots per circuit
  --delays 0,2000,5000  extra waits in ns

The IQM token is read from the IQM_TOKEN environment variable. Never paste it
into this file, a notebook cell, a chat or GitHub.
"""
import argparse
import datetime as dt
import json
import os
import sys

import numpy as np
import stim
import pymatching
from qiskit import QuantumCircuit, transpile

import time_aware as ta

URL = "https://resonance.iqm.tech/"
QC_NAME = "garnet"
OUT = "results"


# ------------------------------------------------------------------ circuits
def measurement_order():
    order = []
    for mom in ta.native_moments(1):
        for name, qs in mom:
            if name in ("MR", "M"):
                order += list(qs)
    return order


def build_qiskit(place, delay_ns):
    """Qiskit circuit for one round; virtual qubit i = sorted(place)[i]."""
    code = sorted(place)
    idx = {q: i for i, q in enumerate(code)}
    order = measurement_order()
    qc = QuantumCircuit(len(code), len(order), name=f"s17_r1_wait{int(delay_ns)}ns")
    for mom in ta.native_moments(1):
        names = [n for n, _ in mom]
        if ("M" in names or "MR" in names) and delay_ns > 0:
            qc.delay(int(delay_ns), list(range(len(code))), unit="ns")
            qc.barrier()
        for name, qs in mom:
            if name == "H":
                qc.h(idx[qs[0]])
            elif name == "CZ":
                qc.cz(idx[qs[0]], idx[qs[1]])
            elif name in ("MR", "M"):
                for q in qs:
                    qc.measure(idx[q], order.index(q))
            # "R": qubits start in |0>, nothing to add
        qc.barrier()
    return qc


def check_couplers(backend, place):
    """All 24 couplers Surface-17 needs must be available today."""
    names = {backend.index_to_qubit_name(i): i for i in range(backend.num_qubits)}
    edges = {tuple(sorted(e)) for e in backend.coupling_map.get_edges()}
    missing = []
    for mom in ta.native_moments(1):
        for name, qs in mom:
            if name == "CZ":
                a, b = names.get(place[qs[0]]), names.get(place[qs[1]])
                if a is None or b is None or tuple(sorted((a, b))) not in edges:
                    missing.append((place[qs[0]], place[qs[1]]))
    return names, sorted(set(missing))


def compile_all(backend, place, delays):
    names, missing = check_couplers(backend, place)
    if missing:
        sys.exit(f"These couplers are not available on {backend.name} today: {missing}")
    layout = [names[place[q]] for q in sorted(place)]
    circuits = []
    for d in delays:
        t = transpile(build_qiskit(place, d), backend, initial_layout=layout,
                      optimization_level=1, seed_transpiler=1)
        ops = t.count_ops()
        if ops.get("cz", 0) != 24 or "swap" in ops:
            sys.exit(f"Unexpected compilation (extra two-qubit gates): {dict(ops)}")
        circuits.append(t)
    return circuits


# ------------------------------------------------------------------ analysis
def counts_to_meas(counts, n_bits):
    rows = []
    for bits, c in counts.items():
        b = bits.replace(" ", "")
        row = [b[-1 - i] == "1" for i in range(n_bits)]
        rows += [row] * c
    return np.array(rows, dtype=bool)


def model_prediction(place, delay_ns, shots=200_000):
    c = ta.build_circuit(1, place, final_delay=delay_ns)
    det, obs = c.compile_detector_sampler(seed=11).sample(shots, separate_observables=True)
    m = pymatching.Matching.from_detector_error_model(c.detector_error_model(decompose_errors=True))
    pred = m.decode_batch(det)
    return det.mean(axis=0), float(np.mean(np.any(pred != obs, axis=1)))


def analyse(all_counts, delays, place, meta):
    ref = stim.Circuit.generated("surface_code:rotated_memory_z", distance=3, rounds=1)
    conv = ref.compile_m2d_converter()
    n_bits = ref.num_measurements
    out = dict(meta, delays_ns=list(delays), runs=[])
    for counts, d in zip(all_counts, delays):
        meas = counts_to_meas(counts, n_bits)
        det, obs = conv.convert(measurements=meas, separate_observables=True)
        model_c = ta.build_circuit(1, place, final_delay=d)
        m = pymatching.Matching.from_detector_error_model(
            model_c.detector_error_model(decompose_errors=True))
        pred = m.decode_batch(det)
        n = len(meas)
        le = float(np.mean(np.any(pred != obs, axis=1)))
        mdet, mle = model_prediction(place, d)
        run = dict(delay_ns=d, shots=n,
                   detection_rate=det.mean(axis=0).round(4).tolist(),
                   detection_rate_mean=float(det.mean()),
                   logical_error=le,
                   logical_error_se=float(np.sqrt(le * (1 - le) / n)),
                   logical_error_undecoded=float(np.mean(obs)),
                   model_detection_rate_mean=float(mdet.mean()),
                   model_logical_error=mle)
        out["runs"].append(run)
        print(f"wait {d / 1000:4.1f} us | detections: measured {run['detection_rate_mean']:.3f}"
              f"  model {run['model_detection_rate_mean']:.3f} | logical error: measured "
              f"{le:.3f} +/- {run['logical_error_se']:.3f}  model {mle:.3f}")
    return out


def draw(res, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    BLUE, ORANGE, INK, MUTED, GRID = "#257de0", "#f47230", "#1f2328", "#5a606b", "#d5d9df"
    x = np.array(res["delays_ns"]) / 1000
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.4), dpi=200)
    panels = [("detection_rate_mean", "model_detection_rate_mean", "Stabilizer detection rate", None),
              ("logical_error", "model_logical_error", "Logical error after decoding", "logical_error_se")]
    for ax, (kmeas, kmodel, title, kse) in zip(axes, panels):
        meas = np.array([r[kmeas] for r in res["runs"]])
        model = np.array([r[kmodel] for r in res["runs"]])
        ax.plot(x, model * 100, color=BLUE, lw=2, label="time-aware model (predicted)")
        se = np.array([r[kse] for r in res["runs"]]) * 100 if kse else None
        ax.errorbar(x, meas * 100, yerr=se, fmt="o", ms=8, color=ORANGE, mec="white", mew=1.5,
                    capsize=3, label=res["label"])
        ax.set_xlabel("extra wait before measurement (us)", color=MUTED)
        ax.set_ylabel("%", color=MUTED)
        ax.set_title(title, fontsize=11, color=INK, loc="left")
        ax.set_ylim(bottom=0)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.spines["left"].set_color(GRID); ax.spines["bottom"].set_color(GRID)
        ax.tick_params(colors=MUTED); ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
    axes[0].legend(frameon=False, fontsize=9, loc="upper left")
    fig.suptitle(f"Surface-17, one round, on IQM Garnet: model vs {res['label']}  "
                 f"({res['runs'][0]['shots']} shots per point)", fontsize=11, color=INK)
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight", facecolor="white")
    print("saved", path)


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--fake", action="store_true")
    g.add_argument("--real", action="store_true")
    g.add_argument("--job")
    ap.add_argument("--shots", type=int, default=2000)
    ap.add_argument("--delays", default="0,2000,5000")
    a = ap.parse_args()
    delays = [float(v) for v in a.delays.split(",")]
    place = ta.placements()[0]
    os.makedirs(OUT, exist_ok=True)
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%MZ")

    if a.fake:
        from iqm.qiskit_iqm import IQMFakeGarnet
        backend = IQMFakeGarnet()
        circs = compile_all(backend, place, delays)
        result = backend.run(circs, shots=a.shots, seed_simulator=5).result()
        counts = [result.get_counts(i) for i in range(len(circs))]
        meta = dict(mode="fake", label="IQM Garnet simulator", time=stamp)
        tag = "fake"
    else:
        from iqm.qiskit_iqm import IQMProvider
        backend = IQMProvider(URL, quantum_computer=QC_NAME).get_backend()
        if a.real:
            circs = compile_all(backend, place, delays)
            job = backend.run(circs, shots=a.shots)
            jid = job.job_id()
            with open(f"{OUT}/garnet_job.json", "w") as fh:
                json.dump(dict(job_id=jid, delays_ns=delays, shots=a.shots, sent=stamp), fh)
            print("job sent:", jid, "(saved in results/garnet_job.json); waiting for the result...")
        else:
            jid = a.job
            saved = json.load(open(f"{OUT}/garnet_job.json")) if os.path.exists(f"{OUT}/garnet_job.json") else {}
            delays = saved.get("delays_ns", delays)
            job = backend.retrieve_job(jid)
        result = job.result()
        counts = [result.get_counts(i) for i in range(len(delays))]
        meta = dict(mode="real", label="real IQM Garnet", job_id=jid, time=stamp)
        tag = "real"

    res = analyse(counts, delays, place, meta)
    with open(f"{OUT}/garnet_{tag}.json", "w") as fh:
        json.dump(res, fh, indent=1)
    draw(res, f"{OUT}/garnet_{tag}.png")


if __name__ == "__main__":
    main()
