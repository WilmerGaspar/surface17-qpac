# Per-qubit calibrated noise for Deltakit (prototype)

> **This project now lives in its own repository, installable with pip: [deltakit-calibrated-noise](https://github.com/WilmerGaspar/deltakit-calibrated-noise).** New work continues there. This folder stays as the original version, with one correction from 22 December 2026 (below).
>
> **Este proyecto ahora tiene su propio repositorio: [deltakit-calibrated-noise](https://github.com/WilmerGaspar/deltakit-calibrated-noise).** El trabajo nuevo sigue allí. Esta carpeta queda como la versión original, con una corrección del 22 de diciembre de 2026 (abajo).

This folder adds one thing that [Deltakit](https://github.com/Deltakit/deltakit) (Riverlane, Apache-2.0) does not have yet:
a physical noise model whose values come **per qubit and per coupler** from a chip calibration.

Deltakit already has `PhysicalNoise` in `deltakit.explorer.qpu`.
It models gate errors, readout errors and idle T1/T2 decay, but with **one value for the whole chip**.
Real superconducting chips are not uniform: on IQM Garnet, T1 and two-qubit gate errors change a lot from one qubit or coupler to the next.
So where you place a code on the chip changes its logical error rate, and a uniform model cannot see that.

## What is here

| File | What it does |
|---|---|
| `calibrated_noise.py` | `CalibratedPhysicalNoise`, a `NoiseParameters` subclass. It takes T1, T2, 1-qubit gate error, readout flip per qubit and 2-qubit gate error per coupler. It plugs into Deltakit's `QPU` like any other noise model. It also has an optional "decay during gates" switch, which adds T1/T2 decay for the length of each gate. |
| `test_calibrated_noise.py` | 7 tests. The main one: with the same values on every qubit and coupler, `CalibratedPhysicalNoise` gives **the same detector error model as Deltakit's `PhysicalNoise`**. So the per-qubit model reduces to the uniform one when the chip is uniform. One test checks that all 17 qubits wait before any is measured. |
| `export_garnet_calibration.py` | Writes `garnet_calibration.json` from IQM's Garnet example noise model in iqm-client (20 qubits, 30 couplers, plus the 4 Surface-17 placements). |
| `garnet_calibration.json` | The calibration file. Times are in seconds, as Deltakit uses. **Example values, not a live calibration.** |
| `garnet_deltakit.py` | The experiments below. It writes `results/deltakit_garnet.json` and `results/deltakit_garnet.png`. |

The native Surface-17 circuit (H, CZ, reset, measurement) is shared with `../v2` through `../v2/native_circuit.py`.

## Results

![Deltakit models on Garnet](results/deltakit_garnet.png)

400,000 shots per simulation. Error bars are 1 standard error.

**1. Where the code sits on the chip** (3 rounds, logical error per round):

| Model | Placement 0 | Placement 1 | Placement 2 | Placement 3 |
|---|---|---|---|---|
| Deltakit `PhysicalNoise` (chip average) | 2.33 % | 2.33 % | 2.33 % | 2.33 % |
| `CalibratedPhysicalNoise` (per qubit) | 2.25 % | 2.49 % | 2.44 % | 2.29 % |
| `CalibratedPhysicalNoise` + decay during gates | 3.09 % | 3.30 % | 3.31 % | 3.12 % |

The uniform model gives the same number for all 4 placements.
The per-qubit model ranks them: placement 0 is about 10 % better than placement 1.
The last row matches our earlier `../v2` model within about 0.1 % per round (v2: 2.99 / 3.35 / 3.34 / 3.09 %).

**2. Against the real chip.** Job `01a271c9-2936-7343-b72e-4907523920a5` ran one round of Surface-17 on IQM Garnet, with 0, 2 or 5 µs of extra wait before the final measurement.

| Wait | Real chip | Uniform `PhysicalNoise` | Calibrated | Calibrated + decay during gates |
|---|---|---|---|---|
| 0 µs | 2.25 ± 0.33 % | 2.22 % | 2.17 % | 2.73 % |
| 2 µs | 6.70 ± 0.56 % | 5.30 % | 6.00 % | 6.91 % |
| 5 µs | 11.60 ± 0.72 % | 10.84 % | 12.77 % | 13.71 % |
| χ² (3 points) | | 7.4 | 4.1 | 10.9 |

The real-chip column is the hardware data decoded with each model's own error model (PyMatching). It barely changes between models (11.65 % instead of 11.60 % at 5 µs with the second one).

> **Correction (22 December 2026).** The first version of this example added the wait *after* the 8 ancillas had been measured, but on the chip all 17 qubits wait and are then measured together. The code, the table and the figure are now corrected, and a test checks it. The logical errors changed little (for example 13.67 % → 13.71 %, and the decoded chip data 11.30 % → 11.60 % at 5 µs). Without a wait, the error model is exactly the same as before; small changes there are sampling noise. `CalibratedPhysicalNoise` itself, `../v2` and `../v3` did not have this error.

**What this shows, honestly:**
- All three Deltakit-based models follow the rise in error with waiting time. IQM's own simulator (`IQMFakeGarnet`) stays flat at about 2 %, because it does not model the wait.
- With these **example** calibration values, no model fits all three hardware points within the error bars. The "decay during gates" model over-predicts at 5 µs.
- Three points from one job and example calibration values are not enough to choose between the models. The next step is to load the calibration from the day of the job, which is what the JSON loader is for.

## Run it

```bash
pip install deltakit==0.10.2 pymatching matplotlib pytest
```

```bash
python -m pytest -q test_calibrated_noise.py
```

```bash
python garnet_deltakit.py
```

`--quick` uses 50,000 shots instead of 400,000.
Only `export_garnet_calibration.py` needs `iqm-client`; the JSON file is already in the repo.

Tested with deltakit 0.10.2, deltakit-explorer 0.9.4, deltakit-stim 0.2.7, stim 1.16.0, PyMatching 2.4.0.

## Use it in your own code

```python
from deltakit.explorer.qpu import QPU
from calibrated_noise import CalibratedPhysicalNoise

# qubit_map: circuit qubit id -> device qubit name
noise = CalibratedPhysicalNoise.from_json("garnet_calibration.json", qubit_map={0: "QB1", 1: "QB2"})
noisy = QPU(circuit.qubits, native_gates, noise).add_noise_to_circuit(circuit)
```

## Resumen en español

Deltakit (de Riverlane) ya tiene un modelo de ruido físico (`PhysicalNoise`), pero usa **un solo valor para todo el chip**.
Aquí agregamos `CalibratedPhysicalNoise`: los valores vienen **por qubit y por acoplador**, desde un archivo de calibración.
Con valores iguales en todos los qubits da exactamente lo mismo que `PhysicalNoise` (lo prueban los tests).
Con los valores de ejemplo de IQM Garnet, el modelo uniforme da el mismo error en las 4 posiciones del código en el chip, mientras que el modelo por qubit sí las distingue: la posición 0 es un 10 % mejor que la 1.
Frente al chip real, los tres modelos siguen la subida del error con la espera. Pero con valores de ejemplo ninguno ajusta los 3 puntos dentro de las barras de error.
El siguiente paso es cargar la calibración del mismo día del experimento.

**Corrección (22 de diciembre de 2026):** la primera versión medía los 8 qubits auxiliares antes de la espera; en el chip esperan los 17. El código, la tabla y la gráfica ya están corregidos. El error lógico cambió poco.

## License / Licencia

Apache License 2.0, same as the rest of this repository and as Deltakit.
