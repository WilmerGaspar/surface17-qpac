"""Checks of real_decay.py.   python -m pytest test_real_decay.py"""
import numpy as np
import pytest
import real_decay as rd
import time_aware as ta

PLACE = ta.placements()[0]
N = 200_000


def published(wait, rounds=1):
    c = ta.build_circuit(rounds, PLACE, final_delay=wait)
    return c.compile_detector_sampler(seed=21).sample(N).mean(axis=0)


def close(a, b, sigmas=5):
    return np.all(np.abs(a - b) < sigmas * np.sqrt((a * (1 - a) + b * (1 - b)) / N))


@pytest.mark.parametrize("rounds", [1, 3])
def test_without_wait_it_is_the_published_model(rounds):
    det, _ = rd.detectors(rd.sample_bits(rounds, PLACE, 0, N), rounds)
    assert close(det.mean(axis=0), published(0, rounds))


@pytest.mark.parametrize("wait", [2000, 5000])
def test_flips_both_ways_give_the_published_model(wait):
    det, _ = rd.detectors(rd.sample_bits(1, PLACE, wait, N, both_ways=True))
    assert close(det.mean(axis=0), published(wait))


def test_ones_decay_with_the_t1_of_each_qubit():
    clean, wait = dict(ro=0), 5000
    _, order = rd.before_readout(1, PLACE)
    start = rd.sample_bits(1, PLACE, 0, N, scale=clean).mean(axis=0)
    end = rd.sample_bits(1, PLACE, wait, N, scale=clean, seed=10).mean(axis=0)
    t1 = np.array([ta.HW["t1"][PLACE[q]] for q in order])
    assert close(end, start * np.exp(-wait / t1))


def test_a_zero_never_becomes_a_one():
    clean = dict(ro=0)
    before = rd.sample_bits(1, PLACE, 0, 20_000, scale=clean)
    after = rd.sample_bits(1, PLACE, 5000, 20_000, scale=clean)       # same seed, same shots
    assert not np.any(after & ~before) and np.any(before & ~after)
    assert not rd.sample_bits(1, PLACE, 1e9, 1000, scale=clean).any()  # after a very long wait everything is 0


def test_saved_chip_data_is_read_correctly():
    det = [rd.detectors(b)[0].mean() for b in rd.chip_bits()]
    assert np.allclose(det, [0.0815625, 0.1095, 0.13375], atol=1e-6)
