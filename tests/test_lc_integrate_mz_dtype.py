"""integrate_mass_features gives the same result for float32 and float64 m/z.

Thermo and mzML MS1 m/z arrive as float32; integrate_mass_features casts them to
float64 once before its searchsorted loop (#296). The cast must not change output.
"""

from types import SimpleNamespace

import numpy as np
import pandas as pd

from corems.encapsulation.factory.parameters import LCMSParameters
from corems.mass_spectra.calc.lc_calc import LCCalculations

_MZS = (200.1234, 350.5678)
_N_SCANS = 40


def _raw_data(mz_dtype):
    rng = np.random.default_rng(0)
    scans = np.arange(1, _N_SCANS + 1)
    rows = []
    for i, mz in enumerate(_MZS):
        apex = 15 + 10 * i
        intensity = 1e6 * np.exp(-0.5 * ((scans - apex) / 2.5) ** 2) + 10.0
        jitter = rng.normal(0, 1e-4, scans.size)  # within the EIC tolerance
        rows.append(pd.DataFrame({"mz": mz + jitter, "scan": scans, "intensity": intensity}))
    data = pd.concat(rows, ignore_index=True)
    # Same float32 values in both cases, so only the array dtype differs.
    data["mz"] = data["mz"].astype(np.float32).astype(mz_dtype)
    data["intensity"] = data["intensity"].astype(np.float32)
    return data


class _Host(LCCalculations):
    def __init__(self, mz_dtype):
        self.parameters = LCMSParameters(use_defaults=True)
        self.parameters.lc_ms.verbose_processing = False
        self._ms_unprocessed = {1: _raw_data(mz_dtype)}
        self.scan_df = pd.DataFrame(
            {
                "scan": np.arange(1, _N_SCANS + 1),
                "scan_time": np.arange(1, _N_SCANS + 1) * 0.1,
                "ms_level": 1,
            }
        )
        self.eics = {}
        self.mass_features = {
            i: SimpleNamespace(mz=mz, apex_scan=15 + 10 * i, intensity=1e6)
            for i, mz in enumerate(_MZS)
        }

    def _filter_ms2_scans_by_integration_bounds(self, mf_dict=None):
        pass  # LCMSBase hook; no MS2 data here


def _integrate(mz_dtype):
    host = _Host(mz_dtype)
    host.integrate_mass_features(drop_if_fail=True, drop_duplicates=False)
    return {
        k: (mf.start_scan, mf.final_scan, mf._area)
        for k, mf in host.mass_features.items()
    }


def test_integrate_float32_mz_matches_float64():
    result32 = _integrate(np.float32)
    assert len(result32) == len(_MZS)
    assert result32 == _integrate(np.float64)
