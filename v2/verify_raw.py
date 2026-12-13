"""Recompute the Garnet results from IQM's own export of the job.

The file results/iqm_raw_job_01a271c9.json was downloaded from the IQM
Resonance dashboard (job 01a271c9-2936-7343-b72e-4907523920a5). It holds, for
each of the 3 circuits (waits of 0, 2 and 5 us), the counts of every 17-bit
outcome. Character i of each bitstring is classical bit i (the order used by
garnet_experiment.py).

Usage: python verify_raw.py
"""
import json
import numpy as np
import stim
import pymatching
import time_aware as ta

RAW = "results/iqm_raw_job_01a271c9.json"
WAITS_NS = [0, 2000, 5000]

data = json.load(open(RAW))
ref = stim.Circuit.generated("surface_code:rotated_memory_z", distance=3, rounds=1)
conv = ref.compile_m2d_converter()
place = ta.placements()[0]
for circ, wait in zip(data, WAITS_NS):
    rows = []
    for bits, c in circ["sorted_counts"].items():
        rows += [[ch == "1" for ch in bits]] * int(c)
    meas = np.array(rows, dtype=bool)
    det, obs = conv.convert(measurements=meas, separate_observables=True)
    model = ta.build_circuit(1, place, final_delay=wait)
    m = pymatching.Matching.from_detector_error_model(model.detector_error_model(decompose_errors=True))
    le = np.mean(np.any(m.decode_batch(det) != obs, axis=1))
    print(f"wait {wait / 1000:.0f} us | shots {len(meas)} | detection rate {det.mean():.4f} | logical error {le:.4f}")
