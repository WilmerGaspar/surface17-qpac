# v3: radiation error bursts, materials and space

> **This project now lives in its own repository: [qec-radiation-space](https://github.com/WilmerGaspar/qec-radiation-space).** New work continues there. This folder stays as the original version.
>
> **Este proyecto ahora tiene su propio repositorio: [qec-radiation-space](https://github.com/WilmerGaspar/qec-radiation-space).** El trabajo nuevo sigue allí. Esta carpeta queda como la versión original.

**Question:** a particle hit (cosmic ray or radioactivity) can wipe out a superconducting chip for milliseconds. What does that do to Surface-17 on IQM Garnet? How much do materials choices help? What happens if the radiation is 10, 100 or 1000 times stronger, as it could be in space?

This builds on [`../v2`](../v2) (time-aware model of Garnet) and [`../deltakit_proto`](../deltakit_proto) (per-qubit calibrated noise for Deltakit). It reuses the same native circuit and the same `CalibratedPhysicalNoise` model.

## What the literature measured (verified in the original papers)

| Source | What it measured | Quote |
|---|---|---|
| McEwen et al., *Nature Physics* **18**, 107–111 (2022), [arXiv:2104.05219](https://arxiv.org/abs/2104.05219). Google Sycamore, 26 qubits, **before gap engineering** | Hit rate, duration, size | "Events occur independently every 10 seconds on average." / "the decay timescale is tightly grouped in the 25 to 30 ms range" / "The largest detected events correspond to a chip-wide reduction in T1 to less than 1 µs." |
| McEwen et al., [arXiv:2402.15644](https://arxiv.org/abs/2402.15644) (2024). **Gap engineering** (a materials fix: different superconducting gaps across the junction) | T1 during hits | "Strongly gap engineered qubits do not show any degradation in T1 during impact events" |
| Google Quantum AI, *Nature* **638**, 920–926 (2025), [arXiv:2408.13687](https://arxiv.org/abs/2408.13687). Willow, **gap engineered** | Remaining bursts | "We attribute the mitigation of high-energy impact failures to gap-engineered Josephson junctions" / "They occur approximately once an hour, rather than once every few seconds, and they decay with an exponential time constant around 400 µs, rather than tens of milliseconds. We do not yet understand the cause of these events" / bursts "spatially localized to neighborhoods of roughly 30 qubits" |
| Kurilovich et al. (Google), [arXiv:2506.18228](https://arxiv.org/abs/2506.18228) (2025) | What gap engineering does not fix | hits shift qubit frequencies: "The frequency shifts are systematically negative, reach values up to 3 MHz, and last for ∼1 ms" |
| Li et al., *Nat. Commun.* **16**, 4677 (2025), [arXiv:2402.04245](https://arxiv.org/abs/2402.04245) | Where hits come from | "We directly observe QP bursts leading to correlated errors that are induced solely by muons and separate the contributions of muons and γ-rays." |
| Tan, Pattison, McEwen, Preskill, *PRA* **113**, 022450 (2026), [arXiv:2406.18897](https://arxiv.org/abs/2406.18897) | Theory | when the surface code survives bursts that last one round |

## The model

1. **During a burst** every qubit gets an extra decay rate Γ from the quasiparticles: 1/T1' = 1/T1 + Γ and 1/T2' = 1/T2 + Γ/2, on top of its own Garnet calibration. A measured qubit that decays during the first half of the readout is read wrong (as in McEwen 2022). Everything else is the per-qubit Garnet model from `deltakit_proto` (placement 0, decay during gates).
2. **After a hit**, Γ decays as Γ_peak·exp(−t/τ). One Surface-17 round takes 760 ns, so a 25 ms burst lasts about 33,000 rounds. Within a short simulation, Γ is constant.
3. **Hits arrive at random** (Poisson) with rate λ. When hits overlap, their Γ add up (simulated by Monte Carlo).

"Degraded" means the logical error per round is more than twice its no-burst value.

## Results

![Radiation bursts on Surface-17](results/radiation_bursts.png)

**1. How strong a burst hurts.** Without bursts, Surface-17 on Garnet has 3.06 % logical error per round. It doubles when the quasiparticles limit T1 to about **19 µs**. That is only about half of the typical T1 of the qubits used (38.6 µs on average). At T1 ≈ 1 µs, the size of the largest hits measured by Google, the logical qubit is lost (close to 50 %).

**2. One large hit** (peak T1 = 1 µs):

| Chip type | Degraded per hit | Rounds degraded per hit |
|---|---|---|
| No gap engineering (τ = 25 ms) | 74 ms | about 97,000 |
| Gap engineered (τ = 0.4 ms, peak size assumed) | 1.2 ms | about 1,600 |

**3. Share of time the logical qubit is degraded:**

| Hit rate | No gap engineering (1 hit / 10 s on the ground) | Gap engineered (1 burst / hour on the ground) |
|---|---|---|
| ×1 (ground, measured) | 0.74 % | 0.000033 % |
| ×10 (what-if) | 7.1 % | 0.00033 % |
| ×100 (what-if) | 55 % | 0.0033 % |
| ×1000 (what-if) | 100 % | 0.033 % |

## What this shows

- **Materials matter more than the environment here.** On the ground, going from the Sycamore-type to the Willow-type bursts cuts the degraded time by a factor of about 20,000: fewer bursts (once an hour instead of every 10 s) and shorter ones (0.4 ms instead of 25 ms). Google attributes this change to gap engineering, although the two chips also differ in other ways.
- **Without a materials fix, a chip like this could not keep a logical qubit in a 100× harsher environment:** it would be degraded more than half of the time.
- **With gap engineering, even the ×1000 what-if stays below 0.1 % of the time**, if the remaining bursts scale with the particle flux and are not larger than the ones assumed here.

## What this does not model (read before quoting)

- **Garnet's own burst data.** We found no published burst measurements for IQM Garnet. We apply Google's measured parameters to Garnet's calibrated model as a what-if.
- **Space rates are not measured.** ×10, ×100 and ×1000 are scenarios, not orbit data. A real estimate needs a radiation-environment model for a given orbit and shielding. That is a next step.
- **Size of the remaining bursts on gap-engineered chips.** Google does not yet know their cause. We use the same peak (T1 = 1 µs) as for the large hits, which is a pessimistic guess.
- **Frequency shifts** (Kurilovich 2025: up to 3 MHz for about 1 ms) still happen on gap-engineered chips. They cause phase errors and are not in this model yet.
- **Spread in space and the first microseconds.** A hit starts as a local hot spot and spreads over the chip within about 1 ms (McEwen 2022). We apply the burst to all 17 qubits at once. This is reasonable for a 17-qubit patch, since Willow's bursts cover about 30 qubits, but it is not exact.
- **Pauli approximation.** Decay is Pauli-twirled, as in v2 and in Deltakit. Real decay pulls qubits towards |0⟩.
- **Decoder.** Standard matching (PyMatching) that does not know a burst is happening. A decoder that detects the burst and adapts could do better; we have not tested that.

We do not claim new theory. Tan et al. (2026) and others study the surface code under bursts in general. What is new here is putting measured burst parameters on top of a real chip's per-qubit calibration, in open code, and comparing materials choices with harsher environments.

## Next steps

1. Add the frequency-shift phase errors of gap-engineered chips (Kurilovich 2025).
2. Materials sweep: how the degraded time depends on τ (quasiparticle trapping) and on the peak size (gap engineering strength).
3. Real space environments: hit rates from an orbit radiation model instead of multipliers.
4. A radiation-burst noise profile for Deltakit (the stretch goal of the Deltakit proposal).
5. A long run on the real Garnet to look for bursts directly, when machine time allows.

## Run it

Same environment as `../deltakit_proto` (deltakit 0.10.2, PyMatching, matplotlib):

```bash
python radiation_bursts.py
```

It takes about 20 seconds. `--quick` uses 20,000 shots instead of 200,000. Results go to `results/radiation_bursts.json` and `results/radiation_bursts.png`.

## Resumen en español

**Pregunta:** un impacto de radiación (rayo cósmico o radiactividad) puede dejar inservible un chip superconductor durante milisegundos. ¿Qué le pasa a Surface-17 en IQM Garnet, cuánto ayudan los materiales y qué pasa con 10, 100 o 1000 veces más radiación, como podría ocurrir en el espacio?

- **Datos reales (de Google):** sin "ingeniería del gap", un impacto cada 10 segundos que dura de 25 a 30 ms. Con ingeniería del gap (un cambio de materiales en la unión Josephson), una ráfaga por hora que dura unos 0,4 ms.
- **Resultado 1:** el error lógico de Surface-17 se duplica cuando la radiación limita el T1 a unos 19 µs, la mitad del T1 típico de esos qubits. Con los impactos más fuertes (T1 de 1 µs), el qubit lógico se pierde.
- **Resultado 2:** en tierra, sin ingeniería del gap, el qubit lógico está degradado el 0,74 % del tiempo. Con ingeniería del gap, el 0,000033 %: unas 20.000 veces menos.
- **Resultado 3 (escenarios, no medidos):** con 100 veces más impactos, el chip sin ingeniería del gap estaría degradado el 55 % del tiempo. Con ingeniería del gap, incluso con 1000 veces más, menos del 0,1 %.
- **Conclusión:** para llevar computación cuántica al espacio, **la ciencia de materiales es la clave**.
- **Límites:** no hay datos publicados de ráfagas en Garnet, los niveles del espacio son escenarios y no mediciones, y todavía faltan los errores de fase por cambios de frecuencia.

## License / Licencia

Apache License 2.0, same as the rest of this repository.
