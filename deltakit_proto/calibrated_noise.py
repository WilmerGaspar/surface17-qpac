"""A calibration-driven, per-qubit physical noise model for Deltakit (prototype).

Deltakit's ``PhysicalNoise`` uses one T1, one T2 and one error rate per
operation type for the whole chip. Real superconducting chips vary a lot from
qubit to qubit and coupler to coupler. ``CalibratedPhysicalNoise`` takes these
values per qubit and per coupler, so a code placed on different parts of the
same chip gets a different logical error rate.

It plugs into ``deltakit.explorer.qpu.QPU`` like any other ``NoiseParameters``.
With identical values on every qubit and coupler it produces the same noisy
circuit as ``PhysicalNoise`` (see test_calibrated_noise.py).

Licensed under the Apache License, Version 2.0.
"""
from __future__ import annotations

import json
import math
from collections.abc import Hashable, Mapping
from dataclasses import dataclass, field
from pathlib import Path

from deltakit.circuit import Qubit
from deltakit.circuit.gates import (
    I,
    MRX,
    MRY,
    MRZ,
    MX,
    MY,
    MZ,
    OneQubitCliffordGate,
    OneQubitMeasurementGate,
    OneQubitResetGate,
)
from deltakit.circuit.noise_channels import Depolarise1, Depolarise2, PauliChannel1
from deltakit.explorer.qpu import NoiseParameters

QubitId = Hashable


def _idle_pauli_probabilities(t: float, t1: float, t2: float) -> tuple[float, float, float]:
    """Pauli-twirled amplitude and phase damping after waiting ``t`` seconds.

    Same formula as Deltakit's ``PhysicalNoise`` idle noise (Ghosh et al.,
    arXiv:1210.5799): px = py = (1 - e^{-t/T1}) / 4,
    pz = (1 - e^{-t/T2}) / 2 - (1 - e^{-t/T1}) / 4.
    """
    a = 1.0 - math.exp(-t / t1)
    px = py = a / 4.0
    pz = max(0.0, 0.5 * (1.0 - math.exp(-t / t2)) - a / 4.0)
    return px, py, pz


def _pair_key(a: QubitId, b: QubitId) -> frozenset:
    return frozenset((a, b))


@dataclass(kw_only=True)
class CalibratedPhysicalNoise(NoiseParameters):
    r"""Physical noise with per-qubit and per-coupler calibration data.

    All mappings are keyed by the qubits' ``unique_identifier``; two-qubit
    errors are keyed by ``frozenset({id_a, id_b})``.

    Parameters
    ----------
    t1, t2 : Mapping[QubitId, float]
        :math:`T_1` and :math:`T_2` per qubit, in seconds. Requires
        :math:`T_2 \le 2 T_1`.
    p_1_qubit_gate_error : Mapping[QubitId, float]
        Depolarising probability after each one-qubit Clifford gate.
    p_2_qubit_gate_error : Mapping[frozenset, float]
        Two-qubit depolarising probability after each two-qubit gate, per coupler.
    p_readout_flip : Mapping[QubitId, float]
        Probability that a measurement result is flipped, per qubit.
    p_reset_error : Mapping[QubitId, float] | float
        Depolarising probability after a reset. Default 0.
    p_meas_qubit_error : Mapping[QubitId, float] | float
        Depolarising probability on the qubit after a measurement. Default 0.
    gate_times : Mapping[type, float] | None
        Gate durations in seconds, only needed when ``decay_during_gates``.
    decay_during_gates : bool
        If True, qubits also decay with their own T1/T2 while a one- or
        two-qubit gate acts on them (on top of the gate error). Deltakit's
        scheduler only adds idle noise to qubits that are not acting, so this
        option covers decoherence that the gate error does not already include.
    """

    name = "CalibratedPhysicalNoise"

    t1: Mapping[QubitId, float] = field(default_factory=dict)
    t2: Mapping[QubitId, float] = field(default_factory=dict)
    p_1_qubit_gate_error: Mapping[QubitId, float] = field(default_factory=dict)
    p_2_qubit_gate_error: Mapping[frozenset, float] = field(default_factory=dict)
    p_readout_flip: Mapping[QubitId, float] = field(default_factory=dict)
    p_reset_error: Mapping[QubitId, float] | float = 0.0
    p_meas_qubit_error: Mapping[QubitId, float] | float = 0.0
    gate_times: Mapping[type, float] | None = None
    decay_during_gates: bool = False

    # ------------------------------------------------------------------ helpers
    @staticmethod
    def _value(table: Mapping[QubitId, float] | float, qubit_id: QubitId, what: str) -> float:
        if isinstance(table, (int, float)):
            return float(table)
        try:
            return float(table[qubit_id])
        except KeyError:
            msg = f"No {what} given for qubit {qubit_id!r}."
            raise KeyError(msg) from None

    def _check(self) -> None:
        for q, t1 in self.t1.items():
            t2 = self.t2.get(q)
            if t2 is None:
                msg = f"Qubit {q!r} has T1 but no T2."
                raise ValueError(msg)
            if t1 <= 0 or t2 <= 0:
                msg = f"T1 and T2 must be positive (qubit {q!r})."
                raise ValueError(msg)
            if t2 > 2 * t1:
                msg = f"T2 must be at most 2*T1 (qubit {q!r}: T1={t1}, T2={t2})."
                raise ValueError(msg)
        if self.decay_during_gates and not self.gate_times:
            msg = "decay_during_gates=True needs gate_times."
            raise ValueError(msg)

    def idle_pauli_channel(self, qubit: Qubit, t: float) -> PauliChannel1:
        """Idle noise on ``qubit`` after waiting ``t`` seconds (also usable for explicit delays)."""
        qid = qubit.unique_identifier
        px, py, pz = _idle_pauli_probabilities(
            t, self._value(self.t1, qid, "T1"), self._value(self.t2, qid, "T2")
        )
        return PauliChannel1(qubit, px, py, pz)

    # ------------------------------------------------------------------ setup
    def __post_init__(self) -> None:
        self._check()
        self.idle_noise = self.idle_pauli_channel if self.t1 else None

        def gate_noise(noise_context):
            ops = []
            for gate in noise_context.gate_layer.gates:
                if isinstance(gate, I):
                    continue
                if len(gate.qubits) == 2:
                    a, b = gate.qubits
                    key = _pair_key(a.unique_identifier, b.unique_identifier)
                    if key not in self.p_2_qubit_gate_error:
                        msg = f"No two-qubit error given for coupler {sorted(key, key=str)}."
                        raise KeyError(msg)
                    ops.append(Depolarise2(a, b, self.p_2_qubit_gate_error[key]))
                elif isinstance(gate, OneQubitCliffordGate):
                    (q,) = gate.qubits
                    ops.append(
                        Depolarise1(q, self._value(self.p_1_qubit_gate_error, q.unique_identifier,
                                                   "one-qubit gate error"))
                    )
                else:
                    continue
                if self.decay_during_gates:
                    duration = self.gate_times.get(type(gate), 0.0)
                    if duration > 0 and self.t1:
                        ops.extend(self.idle_pauli_channel(q, duration) for q in gate.qubits)
            return ops

        def reset_noise(noise_context):
            return [
                Depolarise1(q, self._value(self.p_reset_error, q.unique_identifier, "reset error"))
                for q in noise_context.gate_layer_qubits(OneQubitResetGate)
            ]

        def measurement_noise(noise_context):
            return [
                Depolarise1(q, self._value(self.p_meas_qubit_error, q.unique_identifier,
                                           "measurement error"))
                for q in noise_context.gate_layer_qubits(OneQubitMeasurementGate)
            ]

        def flip(gate):
            p = self._value(self.p_readout_flip, gate.qubit.unique_identifier, "readout flip")
            return gate.__class__(gate.qubit, p)

        self.gate_noise = [gate_noise]
        self.reset_noise = [reset_noise]
        self.measurement_noise_after = [measurement_noise]
        self.measurement_flip = {g: flip for g in (MX, MY, MZ, MRX, MRY, MRZ)}

    # ------------------------------------------------------------------ loaders
    @classmethod
    def from_calibration(
        cls,
        calibration: Mapping,
        qubit_map: Mapping[QubitId, str] | None = None,
        **kwargs,
    ) -> CalibratedPhysicalNoise:
        """Build the model from a plain calibration dictionary.

        ``calibration`` holds per-device-qubit values (names such as "QB1"):
        ``t1``, ``t2``, ``p_1_qubit_gate_error``, ``p_readout_flip`` as
        {name: value}, and ``p_2_qubit_gate_error`` as {"QB1-QB2": value}.
        ``qubit_map`` maps circuit qubit ids to device names; by default the
        device names themselves are used as ids. Extra keyword arguments are
        passed to the constructor (e.g. ``gate_times``).
        """
        if qubit_map is None:
            qubit_map = {name: name for name in calibration["t1"]}

        def per_qubit(key):
            return {cid: float(calibration[key][dev]) for cid, dev in qubit_map.items()}

        dev_to_cid = {dev: cid for cid, dev in qubit_map.items()}
        p2 = {}
        for pair, value in calibration["p_2_qubit_gate_error"].items():
            a, b = pair.split("-")
            if a in dev_to_cid and b in dev_to_cid:
                p2[_pair_key(dev_to_cid[a], dev_to_cid[b])] = float(value)
        return cls(
            t1=per_qubit("t1"),
            t2=per_qubit("t2"),
            p_1_qubit_gate_error=per_qubit("p_1_qubit_gate_error"),
            p_2_qubit_gate_error=p2,
            p_readout_flip=per_qubit("p_readout_flip"),
            **kwargs,
        )

    @classmethod
    def from_json(cls, path: str | Path, qubit_map: Mapping[QubitId, str] | None = None,
                  **kwargs) -> CalibratedPhysicalNoise:
        """Same as :meth:`from_calibration`, reading the dictionary from a JSON file."""
        return cls.from_calibration(json.loads(Path(path).read_text()), qubit_map, **kwargs)
