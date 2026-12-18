"""Native IQM gate sequence for the d=3 rotated surface code (stim only, no IQM dependency).

Shared by time_aware.py and by the Deltakit prototype in ../deltakit_proto.
"""
import stim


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
