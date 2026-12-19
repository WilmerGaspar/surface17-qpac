"""v3: radiation error bursts on Surface-17 (IQM Garnet calibration), materials and space scenarios.

Usage:
    python radiation_bursts.py           # writes results/ (about a minute)
    python radiation_bursts.py --quick   # fewer shots

The physics, in three steps:

1. A particle hit (cosmic ray or radioactivity) floods the chip with
   quasiparticles. Each qubit then relaxes faster: an extra decay rate Gamma
   adds to its calibrated T1 and T2,
       1/T1' = 1/T1 + Gamma,      1/T2' = 1/T2 + Gamma/2,
   and a measured qubit in |1> that decays during the first half of the
   readout is read wrong (as in McEwen et al. 2022), adding a readout flip of
   (1 - exp(-Gamma * t_meas / 2)) / 2.
   The burst lasts thousands of rounds, so within a short memory experiment
   Gamma is constant. We simulate Surface-17 for many values of Gamma.

2. After the hit, Gamma decays as Gamma_peak * exp(-t / tau). From step 1 we
   get the logical error per round at every moment after the hit.

3. Hits arrive at random (Poisson) with rate lambda. From step 2 we get the
   share of time the logical qubit is degraded and the time-averaged logical
   error per round, for each scenario.

Parameters taken from the literature (see README.md for quotes):
  - no gap engineering (Google Sycamore): lambda = 1/(10 s), tau = 25 ms,
    whole chip, largest events T1 < 1 us   [McEwen et al., Nat. Phys. 18, 107 (2022)]
  - gap engineered (Google Willow): bursts about once an hour, tau about
    400 us, about 30 qubits, cause not yet understood
                                           [Google Quantum AI, Nature 638, 920 (2025)]
  - space: NOT measured. We multiply the hit rate by 10, 100 and 1000 as
    what-if scenarios.

Applying Google's burst parameters to IQM Garnet is itself an assumption:
we found no published burst measurements for Garnet.

Licensed under the Apache License, Version 2.0.
"""
from __future__ import annotations

import argparse
import copy
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "deltakit_proto"))
import garnet_deltakit as gd  # noqa: E402
from calibrated_noise import CalibratedPhysicalNoise  # noqa: E402

ROUND_TIME = 760e-9  # one Surface-17 round on Garnet timings (20 ns PRX, 40 ns CZ, 500 ns readout)
T_MEAS = gd.GT["measurement"]

SCENARIOS = {
    "no gap engineering (Sycamore 2022)": {
        "rate_per_s": 1 / 10, "tau_s": 25e-3,
        "source": "McEwen et al., Nature Physics 18, 107-111 (2022), arXiv:2104.05219",
    },
    "gap engineered (Willow 2025)": {
        "rate_per_s": 1 / 3600, "tau_s": 400e-6,
        "source": "Google Quantum AI, Nature 638, 920-926 (2025), arXiv:2408.13687",
    },
}
PEAK_T1_QP = 1e-6          # largest events: chip-wide T1 below 1 us (McEwen 2022)
RATE_MULTIPLIERS = [1, 10, 100, 1000]  # 1 = measured on the ground; others = space what-ifs
DEGRADED_FACTOR = 2.0      # "degraded" = logical error per round above 2x its no-burst value


# ------------------------------------------------------------------ noise model
def burst_calibration(gamma: float, qubits: list[str]) -> dict:
    """Garnet calibration with an extra quasiparticle decay rate ``gamma`` (1/s) on ``qubits``."""
    cal = copy.deepcopy(gd.CAL)
    if gamma <= 0:
        return cal
    d = (1 - np.exp(-gamma * T_MEAS / 2)) / 2
    for q in qubits:
        cal["t1"][q] = 1 / (1 / cal["t1"][q] + gamma)
        cal["t2"][q] = 1 / (1 / cal["t2"][q] + gamma / 2)
        p = cal["p_readout_flip"][q]
        cal["p_readout_flip"][q] = p + d - 2 * p * d
    return cal


def burst_model(place: dict[int, str], gamma: float) -> CalibratedPhysicalNoise:
    """Per-qubit Garnet model (with decay during gates) while a burst of strength ``gamma`` is on."""
    cal = burst_calibration(gamma, list(place.values()))
    return CalibratedPhysicalNoise.from_calibration(
        cal, qubit_map=place, gate_times=gd.GATE_TIMES, decay_during_gates=True)


def logical_per_round(gamma: float, place: dict[int, str], rounds: int, shots: int) -> tuple[float, float]:
    circ = gd.noisy_stim(burst_model(place, gamma), rounds)
    p, se = gd.logical_error(circ, shots)
    pr = gd.per_round(p, rounds)
    # error propagation of the per-round conversion
    dpr = se * (1 - 2 * p) ** (1 / rounds - 1) / rounds if p < 0.5 else float("nan")
    return pr, dpr


# ------------------------------------------------------------------ analysis
def curve(place, rounds, shots) -> dict:
    gammas = np.concatenate([[0.0], np.logspace(3, np.log10(3e6), 16)])
    rows = []
    for g in gammas:
        pr, dpr = logical_per_round(float(g), place, rounds, shots)
        rows.append({"gamma_per_s": float(g), "t1_qp_us": (1e6 / g) if g > 0 else None,
                     "per_round": pr, "per_round_se": dpr})
        print(f"Gamma = {g:9.3g} /s  (T1 limit {('%.3g us' % (1e6 / g)) if g else 'none':>10})"
              f"  logical error per round {100 * pr:6.2f} %")
    return {"rounds": rounds, "shots": shots, "rows": rows}


def interpolator(rows):
    """p_L per round as a function of Gamma (log-linear interpolation, Gamma=0 below the grid)."""
    g = np.array([r["gamma_per_s"] for r in rows[1:]])
    # the logical error can only grow with the burst strength; near 50 % the per-round
    # conversion amplifies shot noise, so we use the running maximum (monotone envelope)
    p = np.maximum.accumulate(np.array([r["per_round"] for r in rows[1:]]))
    p0 = rows[0]["per_round"]

    def f(gamma):
        gamma = np.asarray(gamma, dtype=float)
        out = np.interp(np.log10(np.clip(gamma, g[0], g[-1])), np.log10(g), p)
        # below the first grid point, blend linearly towards the no-burst value
        low = gamma < g[0]
        out[low] = p0 + (p[0] - p0) * gamma[low] / g[0]
        return out
    return f, p0


def scenario_numbers(f, p0, rate, tau, gamma_peak, seed=11):
    """Degraded time per hit, share of time degraded and time-averaged logical error per round.

    When hits are rare compared with their length (rate * 12 tau < 0.05), each hit is counted on its
    own (exact up to small overlap corrections). Otherwise hits overlap and their decay rates add up,
    so we simulate a random sequence of hits and average over time.
    """
    t = np.linspace(0, 12 * tau, 20001)
    pl = f(gamma_peak * np.exp(-t / tau))
    degraded = pl > DEGRADED_FACTOR * p0
    t_deg = float(t[degraded][-1]) if degraded.any() else 0.0
    out = {"degraded_time_per_hit_s": t_deg, "rounds_degraded_per_hit": t_deg / ROUND_TIME,
           "p_hit_in_1_s": float(1 - np.exp(-rate * 1.0)),
           "p_hit_in_1_h": float(1 - np.exp(-rate * 3600.0))}
    if rate * 12 * tau < 0.05:
        excess_per_hit = float(np.trapezoid(pl - p0, t))  # (logical error per round) x seconds
        out.update(method="single hits", share_of_time_degraded=float(1 - np.exp(-rate * t_deg)),
                   time_averaged_per_round=float(p0 + rate * excess_per_hit))
        return out
    # overlapping hits: shot noise Gamma(t) = sum_i gamma_peak * exp(-(t - t_i)/tau)
    rng = np.random.default_rng(seed)
    dt = tau / 50
    n = int(max(4000 / rate, 400 * tau) / dt)
    hits = rng.poisson(rate * dt, n)
    gam = np.empty(n)
    g, k = 0.0, np.exp(-dt / tau)
    for i in range(n):
        g = g * k + gamma_peak * hits[i]
        gam[i] = g
    gam = gam[int(20 * tau / dt):]  # drop the start-up transient
    pl_t = f(gam)
    out.update(method="Monte Carlo (overlapping hits)",
               share_of_time_degraded=float(np.mean(pl_t > DEGRADED_FACTOR * p0)),
               time_averaged_per_round=float(np.mean(pl_t)))
    return out


def draw(curve_data, f, p0, table, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = {"no gap engineering (Sycamore 2022)": "#d1495b", "gap engineered (Willow 2025)": "#00798c"}
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(17, 5.2))

    rows = curve_data["rows"][1:]
    t1 = np.array([r["t1_qp_us"] for r in rows])
    pr = np.array([100 * r["per_round"] for r in rows])
    se = np.array([100 * r["per_round_se"] for r in rows])
    a.errorbar(t1, pr, yerr=np.nan_to_num(se), fmt="o", mfc="white", color="#333", ms=6, capsize=2,
               label="simulated (3 rounds, 200k shots)")
    g_line = np.logspace(np.log10(rows[0]["gamma_per_s"]), np.log10(rows[-1]["gamma_per_s"]), 300)
    a.plot(1e6 / g_line, 100 * f(g_line), "-", color="#333", lw=2, label="curve used below (monotone)")
    a.axhline(100 * p0, color="#888", ls="--", lw=1)
    a.text(t1.max(), 100 * p0 + 1.2, f"no burst: {100 * p0:.2f} %", ha="left", va="bottom", color="#555", fontsize=9)
    a.axhline(50, color="#bbb", ls=":", lw=1)
    a.text(t1.max(), 48.5, "50 % = information lost", ha="left", va="top", color="#777", fontsize=9)
    a.legend(frameon=False, fontsize=9, loc="center left")
    a.set_xscale("log")
    a.invert_xaxis()
    a.set_xlabel("T1 limit from the quasiparticle burst (µs)  →  stronger burst")
    a.set_ylabel("logical error per round (%)")
    a.set_title("Surface-17 on Garnet during a burst", loc="left")

    for name, s in SCENARIOS.items():
        tau = s["tau_s"]
        t = np.logspace(-5, np.log10(0.3), 400)
        note = "" if name.startswith("no gap") else " (peak size assumed)"
        b.plot(1e3 * t, 100 * f((1 / PEAK_T1_QP) * np.exp(-t / tau)), lw=2.5, color=colors[name],
               label=f"{name}: τ = {tau * 1e3:g} ms{note}")
    b.axhline(100 * p0, color="#888", ls="--", lw=1)
    b.axhline(100 * DEGRADED_FACTOR * p0, color="#888", ls=":", lw=1)
    b.text(0.012, 100 * DEGRADED_FACTOR * p0 * 1.05, "degraded (2x no-burst)", fontsize=9, color="#666")
    b.set_xscale("log")
    b.set_xlabel("time after the particle hit (ms)")
    b.set_ylabel("logical error per round (%)")
    b.set_title(f"After one large hit (peak T1 = {PEAK_T1_QP * 1e6:g} µs)", loc="left")
    b.set_ylim(0, 58)
    b.legend(frameon=False, fontsize=9, loc="upper right")

    for name in SCENARIOS:
        rr = [r for r in table if r["scenario"] == name]
        b_ = [r["rate_multiplier"] for r in rr]
        c.plot(b_, [100 * r["share_of_time_degraded"] for r in rr], "o-", lw=2.5, color=colors[name], label=name)
    c.axvspan(0.8, 1.25, color="#eee", zorder=0)
    c.text(1.0, 2e-6, "ground\n(measured)", ha="center", fontsize=9, color="#555")
    c.text(100, 2e-6, "space what-ifs\n(×10, ×100, ×1000, not measured)", ha="center", fontsize=9, color="#555")
    c.set_xscale("log")
    c.set_yscale("log")
    c.set_xticks(RATE_MULTIPLIERS, [f"×{m}" for m in RATE_MULTIPLIERS])
    c.set_ylim(1e-6, 200)
    c.set_xlabel("particle-hit rate relative to the ground")
    c.set_ylabel("share of time the logical qubit is degraded (%)")
    c.set_title("Materials vs environment", loc="left")
    c.legend(frameon=False, fontsize=9, loc="upper left")

    for ax in (a, b, c):
        ax.grid(alpha=0.3, which="both")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    print("saved", path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    shots = 20_000 if args.quick else 200_000
    out = HERE / "results"
    out.mkdir(exist_ok=True)

    place = gd.placement(0)
    data = curve(place, rounds=3, shots=shots)
    f, p0 = interpolator(data["rows"])

    table = []
    for name, s in SCENARIOS.items():
        for m in RATE_MULTIPLIERS:
            nums = scenario_numbers(f, p0, s["rate_per_s"] * m, s["tau_s"], 1 / PEAK_T1_QP)
            table.append({"scenario": name, "rate_multiplier": m, "rate_per_s": s["rate_per_s"] * m,
                          "tau_s": s["tau_s"], **nums})
            print(f"{name:36s} x{m:<5d} degraded {1e3 * nums['degraded_time_per_hit_s']:7.2f} ms/hit"
                  f" ({nums['rounds_degraded_per_hit']:8.0f} rounds) | share of time degraded"
                  f" {100 * nums['share_of_time_degraded']:9.4g} % | average per round"
                  f" {100 * nums['time_averaged_per_round']:6.3f} %")

    (out / "radiation_bursts.json").write_text(json.dumps({
        "assumptions": {
            "calibration": gd.CAL["source"] if "source" in gd.CAL else "IQM Garnet example noise model",
            "placement": 0, "round_time_s": ROUND_TIME, "peak_t1_qp_s": PEAK_T1_QP,
            "degraded_factor": DEGRADED_FACTOR, "scenarios": SCENARIOS,
            "space": "rate multipliers are what-if scenarios, not measurements",
        },
        "burst_curve": data, "scenarios": table}, indent=1))
    draw(data, f, p0, table, out / "radiation_bursts.png")


if __name__ == "__main__":
    main()
