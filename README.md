# Surface-17 on a 17-qubit machine

**How good must the qubits be for error correction to pay off? A simulation sized for Q-PAC.**

> **New in v2 ([`v2/`](v2/)): a time-aware model of a real chip.** Surface-17 is placed on the coupling map of IQM Garnet (20 qubits), where it fits natively. Every layer now has a duration and idle qubits decay with their own T1 and T2. With IQM's published Garnet model, the logical error is about 2.9 % per round against 2.3 % for the best bare qubit: **about 1.3x from break-even**, crossing between 1.34x and 1.38x better hardware (short and long run). Idle decay causes about two thirds of the logical errors. The folder also checks Pontryagin's minimum-time principle on a qubit.
>
> **Tested on the real IQM Garnet (13 Dec 2026):** one Surface-17 round with 0, 2 and 5 us of extra waiting. The model predicts logical errors of 2.6 / 6.7 / 13.6 %; the chip gave **2.2 ± 0.3 / 6.7 ± 0.6 / 11.6 ± 0.7 %** (2000 shots each). The model does not reproduce the detection rate: at 5 us it predicts 20 % and the chip gave 13 %. See [`v2/README.md`](v2/README.md).
>
> Hardware results on IQM Garnet in this repository were created using IQM Resonance.
>
> **New in v3 ([`v3/`](v3/), now continued in [qec-radiation-space](https://github.com/WilmerGaspar/qec-radiation-space)): radiation bursts, materials and space.** Using burst rates and durations measured by Google (Nature Physics 2022, Nature 2025) on top of Garnet's per-qubit calibration: without gap engineering, Surface-17 would be degraded 0.74 % of the time on the ground and 55 % of the time with 100 times more particle hits. Gap-engineered materials bring this down by a factor of about 20,000. The space levels are what-if scenarios, not measurements.
>
> **New: per-qubit calibrated noise for Deltakit ([`deltakit_proto/`](deltakit_proto/), now continued in [deltakit-calibrated-noise](https://github.com/WilmerGaspar/deltakit-calibrated-noise)).** Riverlane's open-source Deltakit uses one noise value for the whole chip. `CalibratedPhysicalNoise` takes T1, T2, gate and readout errors per qubit and per coupler from a calibration file, and reduces exactly to Deltakit's model when the chip is uniform (tested). On Garnet it tells the 4 Surface-17 placements apart, which the uniform model cannot, and it is compared against the real hardware run.

Q-PAC, the open-architecture quantum computer that Elevate Quantum launched in Denver in March 2026, runs a 17-qubit QuantWare Contralto-A processor. Seventeen is exactly the size of **Surface-17**, the smallest rotated surface code: 9 data qubits and 8 measure qubits (Versluis et al., 2017).

This repository simulates a Surface-17 memory experiment and asks three questions:

1. **Break-even:** at what physical error rate does Surface-17 protect information better than its own physical qubits?
2. **Scaling:** when does a bigger code (distance 5, 49 qubits) start to help?
3. **Decoders:** how much does the choice of decoder matter? The comparison includes decoders from NVIDIA CUDA-Q QEC.

![Surface-17 layout](results/surface17_layout.png)

## Results

| Question | Answer from this simulation |
|---|---|
| Break-even for Surface-17, MWPM decoder | **p < 0.44 %** |
| Break-even, 2-error lookup table (CUDA-Q QEC) | p < 0.26 % |
| Break-even, 1-error lookup table (CUDA-Q QEC) | p < 0.11 % |
| Distance 5 beats distance 3 (rough threshold estimate) | p < 1.2 % |
| Logical error per round at p = 0.1 % | MWPM 0.027 % · 2-error table 0.037 % · 1-error table 0.092 % |

Here p is the physical error rate per gate, reset and measurement. Breaking even means the logical error per round falls below p.

**Takeaway:** on the same 17 qubits and the same noisy samples, the decoder alone moves the break-even point by a factor of 4, from 0.11 % to 0.44 %. The quality of the decoder matters as much as the quality of the qubits.

![Logical vs physical error](results/logical_vs_physical.png)

![Decoder comparison](results/decoder_comparison.png)

All numbers are in [`results/results.csv`](results/results.csv). Each point has at least 400 logical errors, except distance 5 at p = 0.1 %, which has 379. The shaded bands show ±1 standard error.

## What this simulation does not model

- **Uniform noise.** It applies the same error rate p to every gate, reset and measurement. Real devices have different single-qubit, two-qubit and readout errors, plus leakage, crosstalk and idling during measurement.
- **A generic circuit.** It uses Stim's standard CNOT-based syndrome circuit, which may not match Q-PAC's native gates or scheduling.
- **Per-round numbers.** They come from memory experiments of d rounds.
- **A rough threshold.** The estimate compares only two code sizes.
- **No real-time latency.** The PyMatching timing in the CSV is batch throughput on a CPU. CUDA-Q timings are not reported because, in this Python setup, data conversion would dominate them. Real-time decoding is a different problem: Google reported a 63 µs average decoder latency at distance 5 with a 1.1 µs cycle (Nature, 2025).

## Open questions for the Q-PAC team

1. **Layout:** is the Contralto-A coupling map the Surface-17 layout (24 couplers, at most 4 per qubit)? If not, what is it?
2. **Errors:** what are the typical two-qubit gate, single-qubit gate, readout and reset errors, and T1/T2? With those values, this model can place Q-PAC on the curves above.
3. **Measurement:** are mid-circuit measurement and fast reset available? Repeated syndrome rounds need both.
4. **Decoding:** is there a path to real-time decoding, for example the Qblox control stack with NVIDIA NVQLink? Qblox is an NVQLink partner.

## Run it

```bash
pip install -r requirements.txt
```

```bash
python surface17.py --quick
```

```bash
python surface17.py
```

The full run takes about a minute on a laptop CPU. Without CUDA-Q QEC the script runs the MWPM decoder only. To add the lookup-table decoders, install `cudaq-qec` (Linux, or WSL on Windows):

```bash
pip install cudaq-qec
```

Tested with Python 3.13, stim 1.16.0, PyMatching 2.4.0, cudaq-qec 0.9.1 and matplotlib 3.11.2.

| File | Contents |
|---|---|
| `surface17.py` | Layout, simulation, decoders and figures |
| `results/surface17_layout.png` | The 17-qubit layout and its couplers |
| `results/logical_vs_physical.png` | Break-even and distance 3 vs distance 5 |
| `results/decoder_comparison.png` | Three decoders on the same samples |
| `results/results.csv` | Every data point |

## References

- R. Versluis et al., "Scalable Quantum Circuit and Control for a Superconducting Surface Code," *Phys. Rev. Applied* 8, 034021 (2017). Introduces Surface-17.
- Google Quantum AI, "Quantum error correction below the surface code threshold," *Nature* 638, 920–926 (2025).
- C. Gidney, "Stim: a fast stabilizer circuit simulator," *Quantum* 5, 497 (2021).
- PyMatching: https://github.com/oscarhiggott/PyMatching
- NVIDIA CUDA-Q QEC: https://github.com/NVIDIA/cudaq-qec
- Elevate Quantum, Q-PAC launch announcement (BusinessWire, March 2026).

---

## Resumen en español

Q-PAC, la computadora cuántica de Elevate Quantum en Denver, tiene 17 qubits. Esa es exactamente la cantidad que necesita el código de superficie más pequeño, Surface-17. Esta simulación muestra tres cosas:

- Con el mejor decodificador, Surface-17 solo protege mejor que un qubit suelto si el error físico es menor de **0,44 %**.
- Con el decodificador más simple, ese límite baja a **0,11 %**. **El decodificador importa tanto como el hardware.**
- Un código más grande (49 qubits) solo ayuda si el error es menor de aproximadamente **1,2 %**.


---

## License / Licencia

Licensed under the [Apache License, Version 2.0](LICENSE).

Este código está bajo la licencia Apache 2.0: cualquiera puede usarlo, modificarlo y compartirlo, también con fines comerciales, siempre que mantenga el aviso de licencia y cite la fuente.
