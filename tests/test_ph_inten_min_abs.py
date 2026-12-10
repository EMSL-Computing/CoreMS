"""Absolute intensity floor before LC-MS persistent-homology peak picking."""

import pandas as pd

from corems.encapsulation.factory.parameters import LCMSParameters
from corems.encapsulation.factory.processingSetting import (
    LiquidChromatographSetting,
    settings_to_export_dict,
)
from corems.mass_spectra.factory.lc_class import LCMSBase


class _StoredScanLCMS(LCMSBase):
    """LC-MS object without a data file and with a stored scan table."""

    def __init__(self):
        self._scan_frame = None

    @property
    def scan_df(self):
        return self._scan_frame

    @scan_df.setter
    def scan_df(self, value):
        self._scan_frame = value


# Max intensity is 1000. A relative floor of 0.1 keeps intensity > 100.
_INTENSITIES = (50.0, 200.0, 1000.0)


def _frame():
    data = pd.DataFrame(
        {
            "mz": [200.0, 201.0, 202.0],
            "scan": [1, 1, 1],
            "intensity": list(_INTENSITIES),
        }
    )
    scan_df = pd.DataFrame({"scan": [1], "scan_time": [1.0]})
    return data, scan_df


def _target_window():
    return {
        "target_mz_list": [201.0],
        "target_rt_list": [1.0],
        "mz_tolerance_ppm": 20_000,
        "rt_tolerance": 0.5,
    }


class _ProfileHost(_StoredScanLCMS):
    def __init__(self, abs_floor):
        data, scan_df = _frame()
        self.parameters = LCMSParameters()
        self.parameters.lc_ms.ph_inten_min_rel = 0.1
        self.parameters.lc_ms.ph_inten_min_abs = abs_floor
        self.parameters.lc_ms.verbose_processing = False
        self._ms_unprocessed = {1: data}
        self.scan_df = scan_df
        self.mass_features = {}
        self.kept = None
        self.persistence_threshold = None

    def check_if_grid(self, data):
        return True

    def _record(self, data_thres):
        self.kept = sorted(float(value) for value in data_thres["intensity"])

    def _find_mass_features_ph_single(self, data_thres, *args, **kwargs):
        self._record(data_thres)

    def _find_mass_features_ph_partition(
        self, data_thres, dims, persistence_threshold, *args, **kwargs
    ):
        self.persistence_threshold = persistence_threshold
        self._record(data_thres)


class _CentroidHost(_StoredScanLCMS):
    def __init__(self, abs_floor):
        data, scan_df = _frame()
        self.parameters = LCMSParameters()
        self.parameters.lc_ms.ph_inten_min_rel = 0.1
        self.parameters.lc_ms.ph_inten_min_abs = abs_floor
        self.parameters.lc_ms.verbose_processing = False
        self._ms_unprocessed = {1: data}
        self.scan_df = scan_df
        self.mass_features = {}
        self.kept = None

    def roll_up_dataframe(self, df, **kwargs):
        if len(df):
            self.kept = sorted(float(value) for value in df["intensity"])
        return df.iloc[0:0].copy()


def test_ph_inten_min_abs_defaults_to_zero_and_is_exported():
    settings = LiquidChromatographSetting()
    assert settings.ph_inten_min_abs == 0.0
    assert settings_to_export_dict(settings)["ph_inten_min_abs"] == 0.0


def test_zero_absolute_floor_keeps_the_relative_mask():
    profile = _ProfileHost(0.0)
    profile.find_mass_features_ph()
    centroid = _CentroidHost(0.0)
    centroid.find_mass_features_ph_centroid()
    assert profile.kept == [200.0, 1000.0]
    assert centroid.kept == [200.0, 1000.0]


def test_absolute_floor_drops_points_the_relative_floor_would_keep():
    profile = _ProfileHost(500.0)
    profile.find_mass_features_ph()
    centroid = _CentroidHost(500.0)
    centroid.find_mass_features_ph_centroid()
    assert profile.kept == [1000.0]
    assert centroid.kept == [1000.0]


def test_relative_floor_still_drops_points_above_the_absolute_floor():
    profile = _ProfileHost(10.0)
    profile.find_mass_features_ph()
    centroid = _CentroidHost(10.0)
    centroid.find_mass_features_ph_centroid()
    assert profile.kept == [200.0, 1000.0]
    assert centroid.kept == [200.0, 1000.0]


def test_targeted_search_applies_the_absolute_floor():
    profile = _ProfileHost(500.0)
    profile.find_mass_features_ph(
        targeted_search=True, target_search_dict=_target_window()
    )
    centroid = _CentroidHost(500.0)
    centroid.find_mass_features_ph_centroid(
        targeted_search=True, target_search_dict=_target_window()
    )
    assert profile.kept == [1000.0]
    assert centroid.kept == [1000.0]


def test_bpc_sets_the_relative_threshold():
    profile = _ProfileHost(0.0)
    profile.parameters.lc_ms.ph_persis_min_rel = 0.2
    profile.scan_df["bpc"] = 5_000.0
    profile.find_mass_features_ph()
    centroid = _CentroidHost(0.0)
    centroid.scan_df["bpc"] = 5_000.0
    centroid.find_mass_features_ph_centroid()
    assert profile.kept == [1000.0]
    assert profile.persistence_threshold == 1_000.0
    assert centroid.kept == [1000.0]


def test_targeted_bpc_uses_the_run_maximum():
    profile = _ProfileHost(0.0)
    profile._ms_unprocessed[1] = profile._ms_unprocessed[1].iloc[0:1].copy()
    profile.scan_df["bpc"] = 10_000.0
    profile.find_mass_features_ph(
        targeted_search=True, target_search_dict=_target_window()
    )
    centroid = _CentroidHost(0.0)
    centroid._ms_unprocessed[1] = centroid._ms_unprocessed[1].iloc[0:1].copy()
    centroid.scan_df["bpc"] = 10_000.0
    centroid.find_mass_features_ph_centroid(
        targeted_search=True, target_search_dict=_target_window()
    )
    assert profile.mass_features == {}
    assert profile.kept is None
    assert centroid.mass_features == {}
    assert centroid.kept is None


def test_missing_bpc_is_filled_from_loaded_points():
    profile = _ProfileHost(0.0)
    profile.find_mass_features_ph()
    assert profile.scan_df["bpc"].tolist() == [1000.0]


def test_ms2_base_peak_does_not_scale_ms1_thresholds():
    profile = _ProfileHost(0.0)
    profile.parameters.lc_ms.ph_persis_min_rel = 0.2
    profile.scan_df = pd.DataFrame(
        {
            "scan": [1, 2],
            "scan_time": [1.0, 1.2],
            "ms_level": [1, 2],
            "bpc": [1_000.0, 100_000.0],
        }
    )
    profile.find_mass_features_ph()
    assert profile.kept == [200.0, 1000.0]
    assert profile.persistence_threshold == 200.0
