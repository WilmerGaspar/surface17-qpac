"""
Surface-17 on a 17-qubit machine: when does error correction pay off?

Q-PAC (Elevate Quantum, Denver) has a 17-qubit processor. 17 is exactly the
size of the smallest rotated surface code, "Surface-17": 9 data qubits +
8 measure qubits (Versluis et al., Phys. Rev. Applied 8, 034021, 2017).

This script:
  1. draws the Surface-17 layout and counts the couplers it needs;
  2. simulates a surface-code memory experiment under circuit-level noise
     (Stim) for a sweep of physical error rates p;
  3. decodes the same samples with three decoders:
       - minimum-weight perfect matching (PyMatching)
       - lookup table, 1 error   (NVIDIA CUDA-Q QEC, if installed)
       - lookup table, 2 errors  (NVIDIA CUDA-Q QEC, if installed)
  4. compares distance 3 (17 qubits) with distance 5 (49 qubits);
  5. saves figures and a CSV in ./results.

Run:   python surface17.py           (full run, a few minutes)
       python surface17.py --quick   (fast check, fewer shots)
"""

import argparse
import csv
import time
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pymatching
import stim

warnings.filterwarnings("ignore")
try:  # NVIDIA CUDA-Q QEC (pip install cudaq-qec). Linux; on Windows use WSL.
    import cudaq_qec as qec
except Exception:
    qec = None

P_VALUES = [0.001, 0.0015, 0.002, 0.003, 0.005, 0.007, 0.01, 0.015, 0.02]
DISTANCES = [3, 5]
OUT = Path("results")

# Chart colors (validated categorical slots 1-3 + text inks)
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID, EDGE = "#191919", "#666666", "#e6e6e6", "#b3b3b3"

MWPM = "MWPM (PyMatching)"
LUT1 = "Lookup table, 1 error (CUDA-Q QEC)"
LUT2 = "Lookup table, 2 errors (CUDA-Q QEC)"
COLORS = {MWPM: BLUE, LUT2: ORANGE, LUT1: AQUA}


# ---------------------------------------------------------------- circuits
def memory_circuit(d, p):
    """Rotated surface-code Z-memory, d rounds, uniform circuit-level noise p."""
    return stim.Circuit.generated(
        "surface_code:rotated_memory_z",
        distance=d,
        rounds=d,
        after_clifford_depolarization=p,
        after_reset_flip_probability=p,
        before_measure_flip_probability=p,
        before_round_data_depolarization=p,
    )


def per_round(p_shot, rounds):
    """Convert error per experiment into logical error per QEC round."""
    p_shot = np.clip(p_shot, 0, 0.4999)
    return 0.5 * (1 - (1 - 2 * p_shot) ** (1 / rounds))


# ---------------------------------------------------------------- decoders
def make_decoders(circuit, d):
    dem = circuit.detector_error_model(decompose_errors=True)
    matcher = pymatching.Matching.from_detector_error_model(dem)
    # each decoder gets (bool array, same syndromes as Python lists for CUDA-Q)
    decoders = {MWPM: lambda det, det_list: matcher.decode_batch(det).astype(bool)}

    if qec is not None and d == 3:
        raw = str(circuit.detector_error_model())

        def cudaq_decoder(name, **kw):
            dec = qec.get_decoder(name, raw, output="observables", **kw)

            def run(det, det_list):
                res = dec.decode_batch(det_list)
                return np.array([r.result for r in res]) > 0.5

            return run

        decoders[LUT1] = cudaq_decoder("single_error_lut")
        decoders[LUT2] = cudaq_decoder("multi_error_lut", lut_error_depth=2)
    return decoders


def run_point(d, p, max_shots, target_errors, batch, seed):
    circuit = memory_circuit(d, p)
    decoders = make_decoders(circuit, d)
    sampler = circuit.compile_detector_sampler(seed=seed)
    stats = {name: {"shots": 0, "errors": 0, "seconds": 0.0} for name in decoders}
    shots = 0
    while shots < max_shots:
        det, obs = sampler.sample(batch, separate_observables=True)
        # convert once, outside the timer, so timings measure decoding only
        det_list = det.astype(np.uint8).tolist() if len(decoders) > 1 else None
        for name, dec in decoders.items():
            t0 = time.perf_counter()
            pred = dec(det, det_list)
            stats[name]["seconds"] += time.perf_counter() - t0
            stats[name]["errors"] += int(np.any(pred != obs, axis=1).sum())
            stats[name]["shots"] += batch
        shots += batch
        if min(s["errors"] for s in stats.values()) >= target_errors:
            break
    rows = []
    for name, s in stats.items():
        n, k = s["shots"], s["errors"]
        p_shot = k / n
        se = np.sqrt(max(p_shot * (1 - p_shot), 1 / n) / n)
        rows.append({
            "distance": d,
            "qubits": 2 * d * d - 1,
            "p_physical": p,
            "decoder": name,
            "shots": n,
            "logical_errors": k,
            "p_logical_per_shot": p_shot,
            "p_logical_per_round": per_round(p_shot, d),
            "per_round_low": per_round(max(p_shot - se, 0), d),
            "per_round_high": per_round(p_shot + se, d),
            # Batch throughput, not real-time latency. Only reported for PyMatching:
            # the CUDA-Q timings here would be dominated by Python data conversion.
            "mwpm_batch_us_per_round": round(s["seconds"] / n / d * 1e6, 4) if name == MWPM else "",
        })
    return rows


# ---------------------------------------------------------------- analysis
def crossing(x, y1, y2):
    """First p where curve y1 rises above y2 (log-log interpolation)."""
    lx, a, b = np.log(x), np.log(y1), np.log(y2)
    diff = a - b
    for i in range(len(x) - 1):
        if diff[i] < 0 <= diff[i + 1]:
            t = -diff[i] / (diff[i + 1] - diff[i])
            return float(np.exp(lx[i] + t * (lx[i + 1] - lx[i])))
    return None


def series(rows, d, decoder, min_errors=10):
    pts = [r for r in rows if r["distance"] == d and r["decoder"] == decoder
           and r["logical_errors"] >= min_errors]
    pts.sort(key=lambda r: r["p_physical"])
    get = lambda key: np.array([r[key] for r in pts])
    return get("p_physical"), get("p_logical_per_round"), get("per_round_low"), get("per_round_high")


# ---------------------------------------------------------------- figures
def style(ax):
    ax.set_facecolor("white")
    ax.grid(True, which="major", color=GRID, linewidth=0.8)
    ax.grid(False, which="minor")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(EDGE)
    ax.tick_params(colors=INK2, labelsize=9)
    ax.xaxis.label.set_color(INK2)
    ax.yaxis.label.set_color(INK2)


def pct(v, _=None):
    return f"{v * 100:.2g}%"


def plot_layout(path):
    c = memory_circuit(3, 0.001)
    coords = c.get_final_qubit_coordinates()
    measure, xs, edges = set(), set(), set()
    for inst in c.flattened():
        targets = [t.value for t in inst.targets_copy() if t.is_qubit_target]
        if inst.name == "MR":
            measure.update(targets)
        elif inst.name == "H":
            xs.update(targets)
        elif inst.name == "CX":
            edges.update(tuple(sorted(e)) for e in zip(targets[::2], targets[1::2]))
    used = {q for e in edges for q in e}
    data = sorted(used - measure)
    xanc = sorted(measure & xs)
    zanc = sorted(measure - xs)
    neighbors = {q: [b if a == q else a for a, b in edges if q in (a, b)] for q in measure}

    fig, ax = plt.subplots(figsize=(6.4, 6.4), dpi=200)
    fig.patch.set_facecolor("white")
    # stabilizer plaquettes
    for group, color in ((xanc, BLUE), (zanc, ORANGE)):
        for q in group:
            pts = [coords[n] for n in neighbors[q]]
            if len(pts) == 2:
                pts.append(coords[q])
            cx, cy = np.mean(pts, axis=0)
            pts.sort(key=lambda v: np.arctan2(v[1] - cy, v[0] - cx))
            ax.add_patch(plt.Polygon(pts, closed=True, facecolor=color, alpha=0.14,
                                     edgecolor="none", zorder=0))
    for a, b in edges:
        (x1, y1), (x2, y2) = coords[a], coords[b]
        ax.plot([x1, x2], [y1, y2], color=EDGE, linewidth=2, zorder=1)

    def draw(group, marker, color, prefix, size):
        for i, q in enumerate(sorted(group, key=lambda q: (coords[q][1], coords[q][0])), 1):
            x, y = coords[q]
            ax.scatter([x], [y], s=size, marker=marker, color=color, edgecolor="white",
                       linewidth=2, zorder=3)
            ax.text(x, y, f"{prefix}{i}", color="white", ha="center", va="center",
                    fontsize=8, fontweight="bold", zorder=4)

    draw(data, "o", "#3d3d3d", "D", 620)
    draw(xanc, "s", BLUE, "X", 520)
    draw(zanc, "s", ORANGE, "Z", 520)

    degree = {q: sum(q in e for e in edges) for q in used}
    ax.set_title("Surface-17: the smallest surface code fits 17 qubits", color=INK,
                 fontsize=12, loc="left", pad=28)
    ax.text(0, 1.02, f"{len(data)} data (D) + {len(xanc)} X-check + {len(zanc)} Z-check qubits "
            f"= {len(used)} qubits, {len(edges)} couplers, max {max(degree.values())} per qubit",
            transform=ax.transAxes, color=INK2, fontsize=9)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.margins(0.12)
    fig.tight_layout()
    fig.savefig(path, facecolor="white")
    plt.close(fig)
    return len(used), len(edges), max(degree.values())


def plot_threshold(rows, path, pseudo, thr):
    fig, ax = plt.subplots(figsize=(7.6, 5.2), dpi=200)
    fig.patch.set_facecolor("white")
    style(ax)
    pmin, pmax = min(P_VALUES), max(P_VALUES)
    ax.plot([pmin, pmax], [pmin, pmax], color="#9c9c9c", linestyle="--", linewidth=1.5,
            label="Logical = physical error rate")
    for d, color, name in ((3, BLUE, "Distance 3 · 17 qubits (Q-PAC size)"),
                           (5, ORANGE, "Distance 5 · 49 qubits")):
        x, y, lo, hi = series(rows, d, MWPM)
        ax.fill_between(x, lo, hi, color=color, alpha=0.18, linewidth=0)
        ax.plot(x, y, color=color, linewidth=2, marker="o", markersize=5,
                markeredgecolor="white", markeredgewidth=1.2, label=name)
        ax.annotate(f"d={d}", (x[0], y[0]), textcoords="offset points", xytext=(-8, -2),
                    ha="right", va="center", color=INK, fontsize=9)
    if pseudo:
        ax.axvline(pseudo, color=BLUE, linewidth=1, linestyle=":")
        ax.annotate(f"Surface-17 beats its own\nphysical error rate\nonly if p < {pct(pseudo)}",
                    (pseudo, 0.05), xytext=(-6, 0), textcoords="offset points",
                    ha="right", va="center", color=INK, fontsize=8.5)
    if thr:
        ax.axvline(thr, color=ORANGE, linewidth=1, linestyle=":")
        ax.annotate(f"A bigger code (d=5)\nhelps only if p < {pct(thr)}", (thr, 1e-3),
                    xytext=(-6, 0), textcoords="offset points", ha="right", va="center",
                    color=INK, fontsize=8.5)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.xaxis.set_major_formatter(plt.FuncFormatter(pct))
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v * 100:.2g}%"))
    ax.set_xlabel("Physical error rate p (per gate, reset and measurement)")
    ax.set_ylabel("Logical error per QEC round")
    ax.set_title("Surface code memory, circuit-level noise, MWPM decoder",
                 color=INK, fontsize=12, loc="left")
    leg = ax.legend(frameon=True, facecolor="white", edgecolor="none", framealpha=1,
                    fontsize=8.5, loc="lower right")
    for t in leg.get_texts():
        t.set_color(INK)
    fig.tight_layout()
    fig.savefig(path, facecolor="white")
    plt.close(fig)


def plot_decoders(rows, path):
    names = [n for n in (MWPM, LUT2, LUT1) if any(r["decoder"] == n for r in rows)]
    if len(names) < 2:
        return False
    fig, ax = plt.subplots(figsize=(7.6, 5.2), dpi=200)
    fig.patch.set_facecolor("white")
    style(ax)
    for name in names:
        x, y, lo, hi = series(rows, 3, name)
        ax.fill_between(x, lo, hi, color=COLORS[name], alpha=0.18, linewidth=0)
        ax.plot(x, y, color=COLORS[name], linewidth=2, marker="o", markersize=5,
                markeredgecolor="white", markeredgewidth=1.2, label=name)
        dy = {LUT1: 6, LUT2: -4, MWPM: 0}[name]
        ax.annotate(name.split(" (")[0], (x[-1], y[-1]), textcoords="offset points",
                    xytext=(6, dy), ha="left", va="center", color=INK, fontsize=8.5)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.xaxis.set_major_formatter(plt.FuncFormatter(pct))
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v * 100:.2g}%"))
    ax.set_xlim(right=max(P_VALUES) * 3.2)
    ax.set_xlabel("Physical error rate p")
    ax.set_ylabel("Logical error per QEC round")
    ax.set_title("Same 17 qubits, same samples: the decoder changes the result",
                 color=INK, fontsize=12, loc="left")
    leg = ax.legend(frameon=False, fontsize=8.5, loc="upper left")
    for t in leg.get_texts():
        t.set_color(INK)
    fig.tight_layout()
    fig.savefig(path, facecolor="white")
    plt.close(fig)
    return True


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="fewer shots, fast check")
    args = ap.parse_args()
    max_shots = {3: 200_000, 5: 200_000} if args.quick else {3: 2_000_000, 5: 3_000_000}
    target = 50 if args.quick else 400
    OUT.mkdir(exist_ok=True)

    n_q, n_c, deg = plot_layout(OUT / "surface17_layout.png")
    print(f"Surface-17: {n_q} qubits, {n_c} couplers, max {deg} couplers per qubit")
    if qec is None:
        print("CUDA-Q QEC not found: running PyMatching only (pip install cudaq-qec on Linux/WSL).")

    rows = []
    for d in DISTANCES:
        for i, p in enumerate(P_VALUES):
            t0 = time.perf_counter()
            pts = run_point(d, p, max_shots[d], target, batch=50_000, seed=1000 * d + i)
            rows += pts
            best = min(pts, key=lambda r: r["p_logical_per_round"])
            print(f"d={d} p={p:.4f}  logical/round={best['p_logical_per_round']:.2e} "
                  f"({best['decoder']}, {best['logical_errors']} errors / {best['shots']} shots) "
                  f"[{time.perf_counter() - t0:.1f}s]")

    with open(OUT / "results.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    x3, y3, _, _ = series(rows, 3, MWPM)
    x5, y5, _, _ = series(rows, 5, MWPM)
    pseudo = crossing(x3, y3, x3)
    common = sorted(set(x3) & set(x5))
    thr = crossing(np.array(common), np.array([y5[list(x5).index(v)] for v in common]),
                   np.array([y3[list(x3).index(v)] for v in common])) if len(common) > 1 else None
    plot_threshold(rows, OUT / "logical_vs_physical.png", pseudo, thr)
    has_dec = plot_decoders(rows, OUT / "decoder_comparison.png")

    print("\n=== Summary ===")
    if pseudo:
        print(f"Break-even (d=3, MWPM): logical < physical only when p < {pseudo:.2%}")
    if thr:
        print(f"Threshold estimate (d=5 beats d=3): p < {thr:.2%}")
    for name in (LUT2, LUT1):
        x, y, _, _ = series(rows, 3, name)
        if len(x) > 1:
            be = crossing(x, y, x)
            print(f"Break-even (d=3, {name}): "
                  + (f"p < {be:.2%}" if be else "not reached in this sweep"))
    for p in (0.001, 0.003, 0.005):
        for name in (MWPM, LUT2, LUT1):
            r = [r for r in rows if r["distance"] == 3 and r["decoder"] == name
                 and r["p_physical"] == p]
            if r:
                r = r[0]
                t = r["mwpm_batch_us_per_round"]
                extra = f"  decode={t:.3f} us/round (batch throughput, this CPU)" if t != "" else ""
                print(f"p={p:.1%}  {name:38s} logical/round={r['p_logical_per_round']:.2e}{extra}")
    print(f"\nSaved: {OUT}/surface17_layout.png, logical_vs_physical.png"
          f"{', decoder_comparison.png' if has_dec else ''}, results.csv")


if __name__ == "__main__":
    main()
