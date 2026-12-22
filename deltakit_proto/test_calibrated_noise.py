"""Tests for CalibratedPhysicalNoise.  Run with:  python -m pytest -q test_calibrated_noise.py"""
import sys
from pathlib import Path

import numpy as np
import pytest
import deltakit_stim
import stim
from deltakit.circuit import Circuit, GateLayer, Qubit
from deltakit.circuit.gates import CZ, H, MRZ, MZ, RZ
from deltakit.explorer.qpu import QPU, NativeGateSetAndTimes, PhysicalNoise

sys.path.insert(0, str(Path(__file__).resolve().parent))
from calibrated_noise import CalibratedPhysicalNoise  # noqa: E402
from garnet_deltakit import noiseless_native_circuit, noisy_stim  # noqa: E402

GATES = NativeGateSetAndTimes(
    one_qubit_gates={H: 20e-9},
    two_qubit_gates={CZ: 40e-9},
    reset_gates={RZ: 0.0},
    measurement_gates={MZ: 500e-9, MRZ: 500e-9},
)


def _circuit():
    return Circuit.from_stim_circuit(deltakit_stim.Circuit(str(noiseless_native_circuit(2))))


def _noisy(model, circ):
    return QPU(circ.qubits, GATES, model).add_noise_to_circuit(circ).as_stim_circuit()


def test_uniform_values_match_physical_noise():
    circ = _circuit()
    ids = [q.unique_identifier for q in circ.qubits]
    pairs = {frozenset((a.unique_identifier, b.unique_identifier))
             for layer in circ.layers if hasattr(layer, "gates")
             for g in layer.gates if len(g.qubits) == 2 for a, b in [g.qubits]}
    ref = PhysicalNoise(t1=30e-6, t2=10e-6, p_1_qubit_gate_error=1e-3, p_2_qubit_gate_error=6e-3,
                        p_readout_flip=0.025)
    cal = CalibratedPhysicalNoise(
        t1=dict.fromkeys(ids, 30e-6), t2=dict.fromkeys(ids, 10e-6),
        p_1_qubit_gate_error=dict.fromkeys(ids, 1e-3),
        p_2_qubit_gate_error=dict.fromkeys(pairs, 6e-3),
        p_readout_flip=dict.fromkeys(ids, 0.025),
    )
    a = _noisy(ref, circ).detector_error_model(decompose_errors=True)
    b = _noisy(cal, circ).detector_error_model(decompose_errors=True)
    assert a.approx_equals(b, atol=1e-12)


def test_per_qubit_values_are_used():
    circ = Circuit([GateLayer([H(Qubit(0))]), GateLayer([MZ(Qubit(0)), MZ(Qubit(1))])])
    cal = CalibratedPhysicalNoise(
        t1={0: 30e-6, 1: 30e-6}, t2={0: 10e-6, 1: 10e-6},
        p_1_qubit_gate_error={0: 0.01, 1: 0.02},
        p_2_qubit_gate_error={},
        p_readout_flip={0: 0.03, 1: 0.07},
    )
    text = str(_noisy(cal, circ))
    assert "DEPOLARIZE1(0.01) 0" in text
    assert "M(0.03) 0" in text and "M(0.07) 1" in text


def test_missing_coupler_raises():
    circ = _circuit()
    ids = [q.unique_identifier for q in circ.qubits]
    cal = CalibratedPhysicalNoise(
        t1=dict.fromkeys(ids, 30e-6), t2=dict.fromkeys(ids, 10e-6),
        p_1_qubit_gate_error=dict.fromkeys(ids, 1e-3), p_2_qubit_gate_error={},
        p_readout_flip=dict.fromkeys(ids, 0.02),
    )
    with pytest.raises(KeyError):
        _noisy(cal, circ)


def test_t2_above_twice_t1_is_rejected():
    with pytest.raises(ValueError):
        CalibratedPhysicalNoise(t1={0: 10e-6}, t2={0: 30e-6})


def test_decay_during_gates_adds_channels():
    circ = _circuit()
    ids = [q.unique_identifier for q in circ.qubits]
    pairs = {frozenset((a.unique_identifier, b.unique_identifier))
             for layer in circ.layers if hasattr(layer, "gates")
             for g in layer.gates if len(g.qubits) == 2 for a, b in [g.qubits]}
    kw = dict(t1=dict.fromkeys(ids, 30e-6), t2=dict.fromkeys(ids, 10e-6),
              p_1_qubit_gate_error=dict.fromkeys(ids, 1e-3),
              p_2_qubit_gate_error=dict.fromkeys(pairs, 6e-3), p_readout_flip=dict.fromkeys(ids, 0.02))
    def total_error_mass(model):
        dem = _noisy(model, circ).detector_error_model(decompose_errors=True)
        return sum(inst.args_copy()[0] for inst in dem.flattened() if inst.type == "error")

    plain = total_error_mass(CalibratedPhysicalNoise(**kw))
    decay = total_error_mass(CalibratedPhysicalNoise(**kw, decay_during_gates=True,
                                                     gate_times={H: 20e-9, CZ: 40e-9}))
    assert decay > plain * 1.01


@pytest.mark.parametrize("rounds", [1, 2, 3])
def test_native_circuit_keeps_the_detectors_of_the_code(rounds):
    ref = stim.Circuit.generated("surface_code:rotated_memory_z", distance=3, rounds=rounds)
    bits = np.random.default_rng(1).random((200, ref.num_measurements)) < 0.5
    a, b = (c.compile_m2d_converter().convert(measurements=bits, separate_observables=True)
            for c in (ref, noiseless_native_circuit(rounds)))
    assert (a[0] == b[0]).all() and (a[1] == b[1]).all()


def test_all_17_qubits_wait_before_any_is_measured():
    """Before 22 Dec 2026 the example measured the 8 ancillas first and only then added the wait."""
    ids = [q.unique_identifier for q in _circuit().qubits]
    pairs = {frozenset((a.unique_identifier, b.unique_identifier))
             for layer in _circuit().layers if hasattr(layer, "gates")
             for g in layer.gates if len(g.qubits) == 2 for a, b in [g.qubits]}
    model = CalibratedPhysicalNoise(
        t1=dict.fromkeys(ids, 30e-6), t2=dict.fromkeys(ids, 10e-6), p_1_qubit_gate_error=dict.fromkeys(ids, 0.0),
        p_2_qubit_gate_error=dict.fromkeys(pairs, 0.0), p_readout_flip=dict.fromkeys(ids, 0.0))
    assert len(ids) == 17
    waited = set()
    for ins in noisy_stim(model, 1, final_wait=5e-6).flattened():
        if ins.name == "PAULI_CHANNEL_1" and ins.gate_args_copy()[0] > 0.03:  # (1 - e^{-5/30}) / 4 = 0.038
            waited |= {t.value for t in ins.targets_copy()}
        if ins.name in ("M", "MR"):
            assert waited == set(ids)
