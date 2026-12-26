# Surface-17 v2: a time-aware surface code on IQM Garnet

Version 1 simulated the distance-3 rotated surface code (Surface-17) with the
same error rate on every operation. Version 2 makes the qubits "know the time":
every layer has a duration, and idle qubits decay with their own T1 and T2.
The code is placed on the real coupling map of IQM Garnet (20 qubits).

## Results (IQM's published Garnet model, d = 3, 3 rounds, MWPM decoder)

| Question | Answer |
|---|---|
| Does Surface-17 fit on Garnet? | Yes, natively: 17 of 20 qubits, 24 of 30 couplers, one qubit set (4 symmetric placements) |
| Round duration | 760 ns = 100 ns single-qubit + 160 ns CZ + 500 ns measurement (assumed) |
| Logical error per round | **2.88 %** (best physical qubit over the same round: 2.29 %) |
| Share caused by idle decay | about 2/3 (2.88 % -> 1.04 % without decay) |
| Distance to break-even | 1.26x today; crosses at about **1.34x** better hardware |
| Decoder that ignores time | no loss at d = 3 (2.84 % vs 2.88 %) |

![Where time hurts](results/where_time_hurts.png)
![Break-even](results/break_even_garnet.png)

## Time-optimal control (Pontryagin's maximum principle)
`pmp_qubit.py` applies the minimum-time maximum principle to a qubit with
bounded control. Numerically, the Hamiltonian stays constant
(H = M = const >= 0), the rotation axis never changes, and the optimal path is
a great circle on the Bloch sphere. For the gate itself (SU(2), the unit
quaternions), the path is a great circle of the 3-sphere S^3 in 4-D.

Faster gates lower the logical error per round (CZ 2x faster: 2.88 % -> 2.56 %),
but they do not move the break-even ratio, because a bare qubit also gains from
a shorter round. The next step is a minimum-error cost instead of minimum time.

![PMP](results/pmp_bloch.png)

## Limits
Example parameters from `iqm-client`, not live calibration. The measurement
time (500 ns) is an assumption. The model uses Pauli noise only, with no
leakage or crosstalk, a Z-basis memory and 3 rounds.

## Run
```bash
pip install -r requirements.txt
python garnet_mapping.py surface17_on_garnet.png
python pmp_qubit.py results/pmp_bloch.png
python run_v2.py
```

## Correction (26 December 2026)
IQM's example model gives Qiskit's depolarizing parameters. Earlier versions used them directly as Stim's
probability of a Pauli error, which overstated the one-qubit gate errors by 4/3 and the two-qubit gate errors
by 16/15. `time_aware.py` now converts them (3/4 and 15/16), and all results that depend on them, also in
`../deltakit_proto` and `../v3`, were computed again. The logical error per round went from 2.99 % to 2.88 % and the
break-even point from 1.43x to 1.34x. The measured chip data did not change.

## Hardware test on the real IQM Garnet (13 December 2026)
`garnet_experiment.py` sent one round of Surface-17 to the real IQM Garnet
(the 17 qubits of `surface17_on_garnet.png`, all 24 couplers available), with
0, 2 and 5 us of extra waiting before the final measurement, 2000 shots each.
The model is not fitted to this run: it uses only IQM's published example parameters.

| Extra wait | Logical error, model | Logical error, real Garnet | Detection rate, model | Detection rate, real Garnet |
|---|---|---|---|---|
| 0 us | 2.6 % | **2.2 % +/- 0.3 %** | 9.6 % | 8.2 % |
| 2 us | 6.7 % | **6.7 % +/- 0.6 %** | 14.5 % | 11.0 % |
| 5 us | 13.6 % | **11.6 % +/- 0.7 %** | 20.1 % | 13.4 % |

The time-aware model predicts how the logical error grows with waiting time
(within 1 standard error at 2 us; about 15 % pessimistic at 0 and 5 us). The chip did
slightly better than the model, which fits T1 values longer than the example
values in IQM's published model. IQM's own Garnet simulator shows no growth
at all with waiting (`results/garnet_fake.png`), so the time dependence is
something the simulator misses and this model captures.

![Real Garnet vs model](results/garnet_real.png)

Raw numbers: `results/garnet_real.json` (IQM job `01a271c9-2936-7343-b72e-4907523920a5`).
IQM's own export of the job, downloaded from the Resonance dashboard, is in
`results/iqm_raw_job_01a271c9.json`; `python verify_raw.py` recomputes every
number in the table from it.

```bash
python garnet_experiment.py --fake
python garnet_experiment.py --real    # needs IQM_TOKEN
```

## References
- Pontryagin, Boltyanskii, Gamkrelidze, Mishchenko, *The Mathematical Theory of Optimal Processes*, Sec. 2.
- Garon, Glaser, Sugny, "Time-optimal control of SU(2) quantum operations", Phys. Rev. A 88, 043422 (2013).
- Reichardt et al., "Demonstration of quantum computation and error correction with a tesseract code", arXiv:2409.04628.
- Gidney, "Stim: a fast stabilizer circuit simulator", Quantum 5, 497 (2021).
- Higgott, Gidney, "Sparse Blossom: correcting a million errors per core second with minimum-weight matching" (PyMatching v2), arXiv:2303.15933.

## License
Licensed under the [Apache License, Version 2.0](../LICENSE).
