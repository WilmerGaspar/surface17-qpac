"""Surface-17 v2: a time-aware noise model for the d=3 rotated surface code on IQM Garnet.

Version 1 gave every operation the same error p, whatever its duration.
Here every layer of the circuit has a duration, and while a layer runs,
every qubit that is not being measured loses coherence according to its own
T1 and T2. The decoder is built from the same model, so it "knows" how long
each step takes.

Steps:
  1. Stim builds the d=3 memory-Z circuit (CX gates).
  2. Each CX becomes H(target) CZ H(target), the native IQM gates
     (an H is one PRX pulse up to a virtual Z); back-to-back H pairs cancel.
  3. The 17 code qubits are placed on Garnet with the exact embedding found in
     garnet_mapping.py (all 4 symmetric placements are tried).
  4. Noise per layer:
       - DEPOLARIZE1 after each H with that qubit's PRX error,
       - DEPOLARIZE2 after each CZ with that pair's CZ error,
       - X_ERROR before each measurement with that qubit's readout error,
       - idle T1/T2 decay (Pauli-twirled) on every qubit not being measured,
         for the full duration of the layer.
  5. PyMatching decodes; logical error over r rounds -> error per round.

Error rates, T1, T2, PRX = 20 ns and CZ = 40 ns come from IQM's own Garnet
model in iqm-client (example values, not today's calibration). The
measurement time is NOT in that model: 500 ns is an assumption taken from a
published IQM-related 17-qubit device, and it is swept below.
"""
import math
import numpy as np
import networkx as nx
from networkx.algorithms import isomorphism as iso
import stim
import pymatching
from iqm.qiskit_iqm import IQMFakeGarnet
import iqm.qiskit_iqm.fake_backends.fake_garnet as _fg
import inspect, re

# ---------------------------------------------------------------- hardware model
def garnet_params():
    src = inspect.getsource(_fg)

    def block(key):
        i = src.index(key)
        j = src.index("}", src.index("{", i) + 1)
        return src[i:j]

    t1 = {q: float(v) for q, v in re.findall(r'"(QB\d+)": ([0-9.]+)', block("t1s="))}
    t2 = {q: float(v) for q, v in re.findall(r'"(QB\d+)": ([0-9.]+)', block("t2s="))}
    p1 = {q: float(v) for q, v in re.findall(r'"(QB\d+)": ([0-9.]+)', block('"prx"'))}
    i = src.index('"cz": {')
    cz_block = src[i:src.index("}", i + 7)]
    p2 = {}
    for a, b, v in re.findall(r'\("(QB\d+)", "(QB\d+)"\): ([0-9.]+)', cz_block):
        p2[frozenset((a, b))] = float(v)
    ro = {}
    for q, e0, e1 in re.findall(r'"(QB\d+)": \{"0": ([0-9.]+), "1": ([0-9.]+)\}', src):
        ro[q] = (float(e0) + float(e1)) / 2
    return dict(t1=t1, t2=t2, p1=p1, p2=p2, ro=ro)


HW = garnet_params()
DEFAULT_TIMES = dict(t1q=20.0, t2q=40.0, tmeas=500.0)  # ns


def placements():
    """All embeddings of Surface-17 into Garnet: list of {stim_qubit: 'QBn'}."""
    base = stim.Circuit.generated("surface_code:rotated_memory_z", distance=3, rounds=1)
    S = nx.Graph()
    for inst in base.flattened():
        if inst.name == "CX":
            t = [x.value for x in inst.targets_copy()]
            S.add_edges_from(zip(t[::2], t[1::2]))
    be = IQMFakeGarnet()
    C = nx.Graph()
    C.add_nodes_from(range(be.num_qubits))
    C.add_edges_from(be.coupling_map.get_edges())
    out = []
    for m in iso.GraphMatcher(C, S).subgraph_monomorphisms_iter():
        out.append({s: be.index_to_qubit_name(c) for c, s in m.items()})
    return out


# ---------------------------------------------------------------- circuit
def native_moments(rounds):
    """Stim memory-Z circuit split into moments, CX -> H CZ H, H pairs cancelled."""
    c = stim.Circuit.generated("surface_code:rotated_memory_z", distance=3, rounds=rounds)
    moments, cur = [], []
    for inst in c.flattened():
        if inst.name == "TICK":
            moments.append(cur)
            cur = []
            continue
        if inst.name == "CX":
            t = [x.value for x in inst.targets_copy()]
            pairs = list(zip(t[::2], t[1::2]))
            if cur:
                moments.append(cur)
                cur = []
            moments.append([("H", (b,)) for _, b in pairs])
            moments.append([("CZ", p) for p in pairs])
            moments.append([("H", (b,)) for _, b in pairs])
            continue
        if inst.name == "H":
            cur.extend(("H", (x.value,)) for x in inst.targets_copy())
            continue
        if inst.name in ("R", "MR", "M"):
            cur.append((inst.name, tuple(x.value for x in inst.targets_copy())))
            continue
        cur.append(("ANN", inst))  # QUBIT_COORDS, DETECTOR, OBSERVABLE_INCLUDE, ...
    if cur:
        moments.append(cur)

    # cancel H H that are next to each other on the same qubit
    timeline = {}
    for mi, mom in enumerate(moments):
        for gi, (name, qs) in enumerate(mom):
            if name == "ANN":
                continue
            for q in qs:
                timeline.setdefault(q, []).append((mi, gi, name))
    dead = set()
    for q, ops in timeline.items():
        k = 0
        while k + 1 < len(ops):
            if ops[k][2] == "H" and ops[k + 1][2] == "H":
                dead.add(ops[k][:2])
                dead.add(ops[k + 1][:2])
                k += 2
            else:
                k += 1
    cleaned = []
    for mi, mom in enumerate(moments):
        kept = [g for gi, g in enumerate(mom) if (mi, gi) not in dead]
        if any(g[0] != "ANN" for g in kept):
            cleaned.append(kept)
        elif kept:  # only annotations left: attach to previous moment
            cleaned[-1].extend(kept)

    # neighbouring layers of single-qubit gates run in parallel (their qubits
    # are disjoint once the H H pairs are gone), so merge them into one layer
    merged = []
    for mom in cleaned:
        only_h = all(g[0] == "H" for g in mom)
        if merged and only_h and all(g[0] == "H" for g in merged[-1]):
            merged[-1].extend(mom)
        else:
            merged.append(list(mom))
    return merged


def moment_duration(mom, times):
    d = 0.0
    for name, _ in mom:
        if name == "H":
            d = max(d, times["t1q"])
        elif name == "CZ":
            d = max(d, times["t2q"])
        elif name in ("MR", "M"):
            d = max(d, times["tmeas"])
    return d  # initial R counts as zero time


def idle_channel(t, T1, T2):
    a = 1 - math.exp(-t / T1)
    px = py = a / 4
    pz = max(0.0, (1 - math.exp(-t / T2)) / 2 - a / 4)
    return px, py, pz


def build_circuit(rounds, place, times=DEFAULT_TIMES, scale=None, time_blind=False,
                  final_delay=0.0):
    """Noisy Stim circuit on Garnet.

    scale: optional dict multiplying parameters, e.g. {"p2": 0.5, "T2": 2}.
    time_blind=True drops idle decay (what a decoder that ignores time assumes).
    final_delay: extra waiting time (ns) for all code qubits just before the
    final measurement, used by the hardware test of the time model.
    """
    s = dict(p1=1, p2=1, ro=1, T1=1, T2=1)
    if scale:
        s.update(scale)
    code_qubits = sorted(place)
    out = stim.Circuit()
    for mom in native_moments(rounds):
        measured = set()
        for name, qs in mom:
            if name in ("MR", "M"):
                measured |= set(qs)
        if final_delay > 0 and any(name == "M" for name, _ in mom) and not time_blind:
            for q in code_qubits:
                T1 = HW["t1"][place[q]] * s["T1"]
                T2 = min(HW["t2"][place[q]] * s["T2"], 2 * T1)
                out.append("PAULI_CHANNEL_1", [q], list(idle_channel(final_delay, T1, T2)))
            out.append("TICK")
        for name, qs in mom:
            if name == "ANN":
                out.append(qs)
            elif name == "H":
                q = qs[0]
                out.append("H", [q])
                out.append("DEPOLARIZE1", [q], min(0.75, HW["p1"][place[q]] * s["p1"]))
            elif name == "CZ":
                a, b = qs
                out.append("CZ", [a, b])
                p = HW["p2"][frozenset((place[a], place[b]))] * s["p2"]
                out.append("DEPOLARIZE2", [a, b], min(15 / 16, p))
            elif name in ("MR", "M"):
                for q in qs:
                    out.append("X_ERROR", [q], min(0.5, HW["ro"][place[q]] * s["ro"]))
                out.append(name, list(qs))
            elif name == "R":
                out.append("R", list(qs))
        dt = moment_duration(mom, times)
        if dt > 0 and not time_blind:
            for q in code_qubits:
                if q in measured:
                    continue
                T1 = HW["t1"][place[q]] * s["T1"]
                T2 = min(HW["t2"][place[q]] * s["T2"], 2 * T1)
                px, py, pz = idle_channel(dt, T1, T2)
                out.append("PAULI_CHANNEL_1", [q], [px, py, pz])
        out.append("TICK")
    return out


def round_time(times=DEFAULT_TIMES):
    """Duration of one syndrome round and how it splits (ns)."""
    moms = native_moments(rounds=3)
    # the 2nd round: moments between the 1st and 2nd MR
    idx = [i for i, m in enumerate(moms) if any(g[0] == "MR" for g in m)]
    one = moms[idx[0] + 1: idx[1] + 1]
    split = {"single-qubit (H/PRX)": 0.0, "two-qubit (CZ)": 0.0, "measurement": 0.0}
    for m in one:
        d = moment_duration(m, times)
        names = {g[0] for g in m}
        if "MR" in names:
            split["measurement"] += d
        elif "CZ" in names:
            split["two-qubit (CZ)"] += d
        else:
            split["single-qubit (H/PRX)"] += d
    return sum(split.values()), split


# ---------------------------------------------------------------- simulation
def logical_error(circuit, decode_with=None, target_errors=400, max_shots=400_000,
                  batch=50_000, seed=7):
    """Return (P_L over the whole experiment, shots, errors)."""
    dem_circ = decode_with if decode_with is not None else circuit
    dem = dem_circ.detector_error_model(decompose_errors=True)
    matcher = pymatching.Matching.from_detector_error_model(dem)
    sampler = circuit.compile_detector_sampler(seed=seed)
    shots = errs = 0
    while errs < target_errors and shots < max_shots:
        det, obs = sampler.sample(batch, separate_observables=True)
        pred = matcher.decode_batch(det)
        errs += int(np.sum(np.any(pred != obs, axis=1)))
        shots += batch
    return errs / shots, shots, errs


def per_round(PL, r):
    x = max(0.0, 1 - 2 * PL)
    return 0.5 * (1 - x ** (1 / r)) if x > 0 else 0.5


def physical_reference(times=DEFAULT_TIMES, qubits=None, T1_scale=1.0, T2_scale=1.0):
    """Error of the best single Garnet qubit left alone for one round.

    Returns the error averaged over the six cardinal states (|0>,|1>,|+>,|->,
    |+i>,|-i>), which for a Pauli channel is 2/3 (px+py+pz).
    """
    T, _ = round_time(times)
    best = 1.0
    for q in (qubits or HW["t1"].keys()):
        T1 = HW["t1"][q] * T1_scale
        T2 = min(HW["t2"][q] * T2_scale, 2 * T1)
        px, py, pz = idle_channel(T, T1, T2)
        best = min(best, 2 / 3 * (px + py + pz))
    return best
