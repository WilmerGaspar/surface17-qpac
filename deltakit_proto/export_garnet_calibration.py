"""Write IQM Garnet's example calibration and the Surface-17 placements to a JSON file.

Run once, in an environment with iqm-client installed:
    python export_garnet_calibration.py garnet_calibration.json

The values come from IQM's own Garnet noise model shipped in iqm-client
(IQMFakeGarnet). They are example values, not a live calibration of the chip.
Times are converted to seconds, the unit Deltakit uses.
"""
import json
import sys
from importlib.metadata import version
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "v2"))
import time_aware as ta  # noqa: E402
from iqm.qiskit_iqm import IQMFakeGarnet  # noqa: E402

NS = 1e-9
hw = ta.HW
backend = IQMFakeGarnet()
out = {
    "source": f"IQM Garnet example noise model, iqm-client {version('iqm-client')} (IQMFakeGarnet); "
              "not a live calibration",
    "units": "seconds for times, probabilities for errors (gate errors: probability of a Pauli error, "
             "3/4 and 15/16 of the depolarizing parameters in IQM's model)",
    "qubits": sorted(hw["t1"], key=lambda q: int(q[2:])),
    "couplers": sorted({tuple(sorted((backend.index_to_qubit_name(a), backend.index_to_qubit_name(b)),
                                     key=lambda q: int(q[2:])))
                        for a, b in backend.coupling_map.get_edges()},
                       key=lambda e: (int(e[0][2:]), int(e[1][2:]))),
    "t1": {q: v * NS for q, v in hw["t1"].items()},
    "t2": {q: v * NS for q, v in hw["t2"].items()},
    "p_1_qubit_gate_error": hw["p1"],
    "p_2_qubit_gate_error": {"-".join(sorted(k, key=lambda q: int(q[2:]))): v for k, v in hw["p2"].items()},
    "p_readout_flip": hw["ro"],
    "gate_times": {"one_qubit": ta.DEFAULT_TIMES["t1q"] * NS, "two_qubit": ta.DEFAULT_TIMES["t2q"] * NS,
                   "measurement": ta.DEFAULT_TIMES["tmeas"] * NS, "reset": 0.0,
                   "note": "PRX 20 ns and CZ 40 ns from IQM's model; 500 ns measurement is an assumption"},
    "surface17_placements": [{str(k): v for k, v in sorted(p.items())} for p in ta.placements()],
}
Path(sys.argv[1]).write_text(json.dumps(out, indent=1) + "\n")
print("wrote", sys.argv[1], "with", len(out["qubits"]), "qubits,", len(out["couplers"]), "couplers,",
      len(out["surface17_placements"]), "placements")
