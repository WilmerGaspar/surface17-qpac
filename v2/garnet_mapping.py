# Places the Surface-17 code (d=3 rotated surface code, Stim layout) on the IQM Garnet
# coupling map shipped with iqm-client, and draws which chip qubit plays which role.
# Usage: python garnet_mapping.py surface17_on_garnet.png
# Needs: pip install "iqm-client[qiskit]" networkx stim matplotlib
import collections, sys
import networkx as nx
from networkx.algorithms import isomorphism as iso
import stim
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from iqm.qiskit_iqm import IQMFakeGarnet

out = sys.argv[1]
c = stim.Circuit.generated("surface_code:rotated_memory_z", distance=3, rounds=1)
S = nx.Graph(); meas=set(); xmeas=set()
for inst in c.flattened():
    t = [x.value for x in inst.targets_copy() if x.is_qubit_target]
    if inst.name in ("CX","CZ"):
        for a,b in zip(t[::2], t[1::2]): S.add_edge(a,b)
    if inst.name in ("MR","R") : pass
    if inst.name == "MR": meas |= set(t)
    if inst.name == "H": xmeas |= set(t)
data = set(S.nodes()) - meas
xmeas &= meas; zmeas = meas - xmeas
print("data", len(data), "Xmeas", len(xmeas), "Zmeas", len(zmeas))

be = IQMFakeGarnet()
C = nx.Graph(); C.add_nodes_from(range(be.num_qubits))
C.add_edges_from(be.coupling_map.get_edges())
name = {i: be.index_to_qubit_name(i) for i in range(be.num_qubits)}

# grid coordinates for the chip: embed chip into a square grid
grid = nx.grid_2d_graph(8, 8)
gm = iso.GraphMatcher(grid, C)
emb = next(gm.subgraph_monomorphisms_iter())
pos = {v: k for k, v in emb.items()}
# rotate 45 degrees so it looks like a diamond lattice
pos = {q: ((x - y), -(x + y)) for q, (x, y) in pos.items()}
# make QB1 at top
emb17 = next(iso.GraphMatcher(C, S).subgraph_monomorphisms_iter())   # chip -> s17
role = {}
for chipq, sq in emb17.items():
    role[chipq] = "data" if sq in data else ("X" if sq in xmeas else "Z")
used_edges = {frozenset((a, b)) for a, b in C.edges() if a in emb17 and b in emb17 and S.has_edge(emb17[a], emb17[b])}

col = {"data": "#257de0", "X": "#f47230", "Z": "#00b894", None: "#c9ced6"}
fig, ax = plt.subplots(figsize=(7.2, 7.6), dpi=200)
for a, b in C.edges():
    used = frozenset((a, b)) in used_edges
    (x1, y1), (x2, y2) = pos[a], pos[b]
    ax.plot([x1, x2], [y1, y2], color="#3a3f47" if used else "#d5d9df",
            lw=2.6 if used else 1.4, ls="-" if used else (0, (3, 3)), zorder=1)
for q in C.nodes():
    r = role.get(q)
    x, y = pos[q]
    ax.scatter([x], [y], s=900, color=col[r], edgecolor="white", linewidth=2, zorder=2)
    ax.text(x, y, name[q].replace("QB", ""), ha="center", va="center", fontsize=10,
            color="white" if r else "#5a606b", fontweight="bold", zorder=3)
from matplotlib.lines import Line2D
h = [Line2D([], [], marker="o", ls="", ms=13, color=col[k], label=l) for k, l in
     [("data", "Data qubit (9)"), ("Z", "Z-measure qubit (4)"), ("X", "X-measure qubit (4)"), (None, "Unused (3)")]]
h.append(Line2D([], [], color="#3a3f47", lw=2.6, label="Coupler used (24)"))
h.append(Line2D([], [], color="#d5d9df", lw=1.4, ls=(0, (3, 3)), label="Coupler unused (6)"))
ax.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, -0.13), ncol=3, frameon=False, fontsize=9)
ax.set_title("Surface-17 mapped onto IQM Garnet (20 qubits)\nfrom IQM's published coupling map (iqm-client)",
             fontsize=12)
ax.set_aspect("equal"); ax.axis("off")
fig.tight_layout()
fig.savefig(out, bbox_inches="tight", facecolor="white")
print("unused:", sorted(name[q] for q in C.nodes() if q not in emb17))
print("roles:", {name[q]: role[q] for q in sorted(role)})
