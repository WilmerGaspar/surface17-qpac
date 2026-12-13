"""Surface-17 v2 on IQM Garnet: runs every experiment and draws the figures.

Usage:  python run_v2.py            (about 1 minute on a laptop CPU)
Output: results/v2_results.csv, results/where_time_hurts.png,
        results/break_even_garnet.png
"""
import csv
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import time_aware as ta

R = 3                      # rounds (= distance, as in v1)
TARGET = 3000              # logical errors to collect per point
OUT = "results"
BLUE, ORANGE, INK, MUTED, GRID, BASE = "#257de0", "#f47230", "#1f2328", "#5a606b", "#d5d9df", "#8a919c"
D = ta.DEFAULT_TIMES
os.makedirs(OUT, exist_ok=True)
rows = []


def run(place, **kw):
    decode_with = kw.pop("decode_with", None)
    c = ta.build_circuit(R, place, **kw)
    PL, shots, errs = ta.logical_error(c, decode_with=decode_with, target_errors=TARGET)
    return ta.per_round(PL, R), shots, errs


def record(group, name, eps, shots, errs, phys=None, round_ns=None):
    rows.append(dict(group=group, scenario=name, logical_per_round=f"{eps:.5f}",
                     physical_per_round="" if phys is None else f"{phys:.5f}",
                     round_ns="" if round_ns is None else f"{round_ns:.0f}",
                     shots=shots, logical_errors=errs))
    extra = "" if phys is None else f"   physical {phys:.4f}   ratio {eps / phys:.2f}"
    print(f"{group:10s} {name:34s} logical {eps:.4f}{extra}")


# 1. the 4 ways to place the code on Garnet ----------------------------------
places = ta.placements()
best_i, best = None, 1.0
for i, p in enumerate(places):
    e, s, n = run(p)
    record("placement", f"placement {i}", e, s, n)
    if e < best:
        best_i, best = i, e
P = places[best_i]
T0, split = ta.round_time(D)
phys0 = ta.physical_reference(D)
print(f"best placement: {best_i}; round = {T0:.0f} ns {split}")

# 2. where time hurts ---------------------------------------------------------
scen = [
    ("Today's Garnet model (baseline)", {}),
    ("No idle decay at all", dict(time_blind=True)),
    ("No decay during gates", dict(times=dict(D, t1q=0, t2q=0))),
    ("No decay during measurement", dict(times=dict(D, tmeas=0))),
    ("CZ 2x faster (40 -> 20 ns)", dict(times=dict(D, t2q=20))),
    ("PRX 2x faster (20 -> 10 ns)", dict(times=dict(D, t1q=10))),
    ("Measurement 2x faster (500 -> 250 ns)", dict(times=dict(D, tmeas=250))),
    ("T2 doubled (echo pulses)", dict(scale=dict(T2=2))),
    ("Gate errors halved", dict(scale=dict(p1=0.5, p2=0.5))),
    ("Readout error halved", dict(scale=dict(ro=0.5))),
]
sens = []
for name, kw in scen:
    e, s, n = run(P, **kw)
    record("time", name, e, s, n)
    sens.append((name, e))

# decoder that ignores time, on the real (time-aware) noise
blind = ta.build_circuit(R, P, time_blind=True)
e_blind, s, n = run(P, decode_with=blind)
record("decoder", "Decoder blind to time", e_blind, s, n)

# 3. how far from break-even ---------------------------------------------------
fs = [1, 1.25, 1.5, 1.75, 2, 3, 4, 6, 8]
be_log, be_phys = [], []
for f in fs:
    e, s, n = run(P, scale=dict(p1=1 / f, p2=1 / f, ro=1 / f, T1=f, T2=f))
    ph = ta.physical_reference(D, T1_scale=f, T2_scale=f)
    record("breakeven", f"everything {f}x better", e, s, n, ph, T0)
    be_log.append(e); be_phys.append(ph)

with open(f"{OUT}/v2_results.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)

# ---------------------------------------------------------------- figure 1
sens_sorted = sorted(sens, key=lambda t: t[1])
fig, ax = plt.subplots(figsize=(8.4, 5.2), dpi=200)
y = np.arange(len(sens_sorted))[::-1]
for yi, (name, e) in zip(y, sens_sorted):
    base = name.startswith("Today")
    ax.barh(yi, e * 100, height=0.62, color=BASE if base else BLUE)
    ax.text(e * 100 + 0.04, yi, f"{e * 100:.2f}%", va="center", fontsize=9, color=INK)
ax.set_yticks(y)
ax.set_yticklabels([n for n, _ in sens_sorted], fontsize=9.5, color=INK)
ax.set_xlabel("Logical error per round (%)  -  lower is better", color=MUTED)
ax.set_xlim(0, max(e for _, e in sens) * 100 * 1.15)
for s_ in ("top", "right"):
    ax.spines[s_].set_visible(False)
ax.spines["left"].set_color(GRID); ax.spines["bottom"].set_color(GRID)
ax.tick_params(colors=MUTED)
ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True)
ax.set_title("Surface-17 on IQM Garnet: where time hurts the logical qubit\n"
             f"d=3, {R} rounds, round = {T0:.0f} ns, MWPM decoder, IQM's published Garnet model",
             fontsize=11, color=INK, loc="left")
fig.tight_layout()
fig.savefig(f"{OUT}/where_time_hurts.png", bbox_inches="tight", facecolor="white")

# ---------------------------------------------------------------- figure 2
log_r = np.log(np.array(be_log) / np.array(be_phys))
k = next(i for i in range(len(fs) - 1) if log_r[i] > 0 >= log_r[i + 1])
f_cross = np.exp(np.interp(0, [log_r[k + 1], log_r[k]], [np.log(fs[k + 1]), np.log(fs[k])]))
fig, ax = plt.subplots(figsize=(8.4, 5.2), dpi=200)
ax.plot(fs, np.array(be_phys) * 100, color=ORANGE, lw=2, marker="o", ms=6,
        markeredgecolor="white", markeredgewidth=1.5)
ax.plot(fs, np.array(be_log) * 100, color=BLUE, lw=2, marker="o", ms=6,
        markeredgecolor="white", markeredgewidth=1.5)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xticks(fs); ax.set_xticklabels([f"{f:g}x" for f in fs])
ax.minorticks_off()
yt = [0.05, 0.1, 0.2, 0.5, 1, 2, 3]
ax.set_yticks(yt); ax.set_yticklabels([f"{v:g}%" for v in yt])
ax.text(fs[-1] * 1.06, be_phys[-1] * 100, "best single\nGarnet qubit", va="center", fontsize=9, color=INK)
ax.text(fs[-1] * 1.06, be_log[-1] * 100, "Surface-17\nlogical qubit", va="center", fontsize=9, color=INK)
ax.axvline(f_cross, color=MUTED, lw=1, ls=(0, (3, 3)))
ax.text(f_cross * 1.04, 2.6, f"break-even at about {f_cross:.2f}x", fontsize=9, color=INK)
ax.annotate(f"today's model:\nlogical {be_log[0] * 100:.2f}% vs\nphysical {be_phys[0] * 100:.2f}%",
            xy=(1, be_log[0] * 100), xytext=(0.95, 0.075), fontsize=9, color=INK,
            arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
ax.set_xlim(0.92, fs[-1] * 1.6)
ax.set_xlabel("Every error rate divided by f, and T1, T2 multiplied by f", color=MUTED)
ax.set_ylabel("Error per round (log scale)", color=MUTED)
for s_ in ("top", "right"):
    ax.spines[s_].set_visible(False)
ax.spines["left"].set_color(GRID); ax.spines["bottom"].set_color(GRID)
ax.tick_params(colors=MUTED)
ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
ax.set_title("How far is Garnet from break-even for Surface-17?\n"
             f"same {T0:.0f} ns round for both; physical = best qubit, error averaged over 6 states",
             fontsize=11, color=INK, loc="left")
fig.tight_layout()
fig.savefig(f"{OUT}/break_even_garnet.png", bbox_inches="tight", facecolor="white")
print(f"break-even crossing at f = {f_cross:.2f}")
print("saved figures and CSV in", OUT)
