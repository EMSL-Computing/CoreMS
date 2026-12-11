"""The magnitude-mode FT frequency axis matches numpy's rfft bins (#296).

The axis was arange(L) * bandwidth / L with L = N/2 + 1 rfft points, so frequencies
were low (and m/z high) by 2/N, an error that changed with zero filling.
"""

from types import SimpleNamespace

import numpy as np
import pytest

from corems.transient.calc.TransientCalc import TransientCalculations


class _Transient(TransientCalculations):
    def __init__(self, bandwidth, number_of_zero_fills):
        self.bandwidth = bandwidth
        self.parameters = SimpleNamespace(number_of_zero_fills=number_of_zero_fills)
        self._qpd_enabled = 0
        self._exc_low_freq = 1.0
        self._exc_high_freq = bandwidth


@pytest.mark.parametrize("number_of_zero_fills", [1, 2])
def test_magnitude_ft_peak_at_tone_frequency(number_of_zero_fills):
    bandwidth = 1.0e6  # Hz; sampling rate is 2 * bandwidth
    n = 4096
    tone = 300 * (2 * bandwidth) / n  # exactly on an rfft bin
    t = np.arange(n) / (2 * bandwidth)
    transient = np.cos(2 * np.pi * tone * t)

    freq, magnitude = _Transient(bandwidth, number_of_zero_fills).perform_magniture_mode_ft(
        transient
    )

    assert freq[np.argmax(magnitude)] == pytest.approx(tone, rel=1e-12)
