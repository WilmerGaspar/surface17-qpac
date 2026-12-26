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
| Logical error per round | **2.88 +/- 0.05 %** (best physical qubit over the same round: 2.29 %) |
| Share caused by idle decay | about 2/3 (2.88 +/- 0.05 % -> 1.04 +/- 0.02 % without decay) |
| Distance to break-even | 1.26 +/- 0.02x today; crosses at about **1.34 +/- 0.02x** better hardware |
| Decoder that ignores time | no measurable loss at d = 3 (2.84 +/- 0.05 % vs 2.88 +/- 0.05 %) |

The +/- values are 1 standard error from sampling only. They do not include the uncertainty of the example
parameters. A longer run with 1,000,000 shots per point and other random seeds gives 2.92 +/- 0.01 % per round,
1.06 +/- 0.01 % without decay, 1.28x from break-even today and a crossing at about 1.38x. The table keeps
the shorter run that `run_v2.py` reproduces.

![Where time hurts](results/where_time_hurts.png)
![Break-even](results/break_even_garnet.png)

## Time-optimal control (Pontryagin's maximum principle)
`pmp_qubit.py` applies the minimum-time maximum principle to a qubit with
bounded control. Numerically, the Hamiltonian stays constant
(H = M = const >= 0), the rotation axis never changes, and the optimal path is
a great circle on the Bloch sphere. For the gate itself (SU(2), the unit
quaternions), the path is a great circle of the 3-sphere S^3 in 4-D.

Faster gates lower the logical error per round (CZ 2x faster: 2.88 % -> 2.56 %),
but they barely move the break-even ratio (1.28x -> 1.25x in the longer run), because
a bare qubit also gains from a shorter round. The next step is a minimum-error cost instead of minimum time.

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
| 0 us | 2.6 % | **2.2 % +/- 0.3 %** | 9.6 % | 8.2 % +/- 0.3 % |
| 2 us | 6.7 % | **6.7 % +/- 0.6 %** | 14.5 % | 11.0 % +/- 0.3 % |
| 5 us | 13.6 % | **11.6 % +/- 0.7 %** | 20.1 % | 13.4 % +/- 0.3 % |

**Logical error.** The time-aware model predicts how it grows with waiting time. The model is
above the chip by 1.0, 0.1 and 2.8 standard errors at 0, 2 and 5 us, so it is too pessimistic at 5 us.
IQM's own Garnet simulator shows no growth at all with waiting (`results/garnet_fake.png`).

**Detection rate.** Here the model does not match the chip. It is too high at every wait, and the gap
grows from 1.5 to 6.7 percentage points. Agreement in the logical error is therefore not proof
that the model is right in detail.

- *Longer T1 and T2 do not explain it.* An earlier version of this page suggested that. We scaled both by the
  same factor, from 1.25 to 3: about 1.25 matches the logical error at 5 us (11.1 %) but still gives 18.1 % detections, and
  2.5 matches the detections (13.6 %) but gives only 6.1 % logical error.
- *One-way decay explains most of the extra growth.* The model uses Pauli noise, which flips a waiting qubit in both
  directions. A real qubit mostly falls from 1 to 0. `real_decay.py` lets the qubits only fall during the final
  wait (figure below). From 0 to 5 us the detection rate then grows by about 5.9 points, against 5.2 +/- 0.4 on
  the chip and 10.4 in the model of the table. The logical error does not improve (13.7 % at 5 us). We added this
  after seeing the data of this job, so it is an explanation, not a prediction. The table keeps the original model.
- *What is left.* A gap of about 1.5 points is there even without waiting, and the logical error at 5 us is still too
  high. We do not know the cause. The parameters are example values, not the calibration of that day.

The errors are 1 standard error from 2000 shots of a single job. They do not include changes of the chip between days.

![Real Garnet vs model](results/garnet_real.png)
![One-way decay](results/real_decay.png)

Raw numbers: `results/garnet_real.json` (IQM job `01a271c9-2936-7343-b72e-4907523920a5`).
IQM's own export of the job, downloaded from the Resonance dashboard, is in
`results/iqm_raw_job_01a271c9.json`; `python verify_raw.py` recomputes the
chip values in the table from it.

```bash
python real_decay.py                  # uses the saved job, no token needed
python -m pytest test_real_decay.py   # needs: pip install pytest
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
