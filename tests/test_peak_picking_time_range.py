"""Untargeted peak picking keeps apexes inside a retention-time window."""

import pandas as pd
import pytest

from corems.encapsulation.factory.parameters import LCMSParameters
from corems.encapsulation.factory.processingSetting import LiquidChromatographSetting
from corems.mass_spectra.factory.lc_class import LCMSBase


class _Host(LCMSBase):
    """LC-MS object without a data file.

    ``scan_df`` stays the frame assigned by the test. The production
    property rebuilds a frame from ``_scan_info`` on every read.
    """

    def __init__(self):
        self._scan_frame = None

    @property
    def scan_df(self):
        return self._scan_frame

    @scan_df.setter
    def scan_df(self, value):
        self._scan_frame = value


def _host(rows, scan_rows, window):
    data = pd.DataFrame(rows, columns=["scan", "mz", "intensity"])
    scan_df = pd.DataFrame(scan_rows, columns=["scan", "scan_time", "ms_level", "bpc"])
    host = _Host()
    host.parameters = LCMSParameters()
    host.parameters.lc_ms.verbose_processing = False
    host.parameters.lc_ms.ph_inten_min_rel = 0.0
    host.parameters.lc_ms.ph_inten_min_abs = 0.0
    host.parameters.lc_ms.ph_persis_min_rel = 0.0
    host.parameters.lc_ms.mass_feature_cluster_rt_tolerance = 0.4
    host.parameters.lc_ms.mass_feature_cluster_mz_tolerance_rel = 1e-5
    host.parameters.lc_ms.peak_picking_time_range = window
    host._ms_unprocessed = {1: data}
    host.scan_df = scan_df
    host.mass_features = {}
    return host


def _apexes(host):
    return sorted(
        (round(feature.mz, 4), round(feature.retention_time, 4))
        for feature in host.mass_features.values()
    )


def test_default_window_keeps_apexes_across_the_run():
    host = _host(
        [(1, 200.0, 100.0), (2, 201.0, 100.0)],
        [(1, 0.5, 1, 100.0), (2, 2.0, 1, 100.0)],
        None,
    )
    assert host.peak_picking_time_bounds is None
    assert host.peak_picking_scan_numbers is None
    host.find_mass_features_ph_centroid()
    assert _apexes(host) == [(200.0, 0.5), (201.0, 2.0)]


def test_neighbor_scan_can_move_the_apex_out_of_the_window():
    """The scan just outside the window is picked, then its apex is dropped.

    A taller point one scan before the window claims the in-window shoulder.
    The reported apex is outside the window, so the feature is not kept.
    Clipping to the window before picking would have kept the shoulder.
    """
    host = _host(
        [(2, 200.0, 5000.0), (3, 200.0, 100.0)],
        [
            (2, 1.00, 1, 5000.0),
            (3, 1.30, 1, 100.0),
        ],
        (1.2, 3.0),
    )
    raw = host._ms_unprocessed[1]
    scan_df = host.scan_df.copy()
    host.find_mass_features_ph_centroid()
    assert _apexes(host) == []
    assert host._ms_unprocessed[1] is raw
    pd.testing.assert_frame_equal(host.scan_df, scan_df)


def test_only_one_ms1_scan_on_each_side_enters_peak_picking():
    """A taller point two MS1 scans outside does not move the in-window apex.

    An MS2 row between those scans is not the neighbor. The previous MS1
    scan is, and it is too weak to take the apex.
    """
    host = _host(
        [
            (1, 210.0, 100_000.0),
            (3, 210.0, 10.0),
            (4, 210.0, 100.0),
            (4, 200.0, 50.0),
        ],
        [
            (1, 1.00, 1, 100_000.0),
            (2, 1.10, 2, 1.0),
            (3, 1.15, 1, 10.0),
            (4, 1.30, 1, 100.0),
        ],
        (1.2, 3.0),
    )
    assert host.peak_picking_time_bounds == (1.2, 3.0)
    assert host.peak_picking_scan_numbers[1] == {3, 4}
    assert host.peak_picking_scan_numbers[2] == set()
    host.find_mass_features_ph_centroid()
    assert _apexes(host) == [(200.0, 1.3), (210.0, 1.3)]


def test_apex_on_the_window_boundary_is_kept():
    host = _host(
        [(1, 200.0, 100.0), (2, 201.0, 100.0)],
        [(1, 1.2, 1, 100.0), (2, 3.0, 1, 100.0)],
        (1.2, 3.0),
    )
    host.find_mass_features_ph_centroid()
    assert _apexes(host) == [(200.0, 1.2), (201.0, 3.0)]


def test_open_time_bounds_limit_only_the_set_side():
    host = _host(
        [(1, 200.0, 100.0), (2, 201.0, 100.0)],
        [(1, 0.5, 1, 100.0), (2, 20.0, 1, 100.0)],
        (1.2, None),
    )
    host.find_mass_features_ph_centroid()
    assert _apexes(host) == [(201.0, 20.0)]


def test_targeted_search_ignores_the_peak_picking_window():
    host = _host(
        [(1, 200.0, 1000.0)],
        [(1, 0.5, 1, 1000.0)],
        (1.2, 10.0),
    )
    host.find_mass_features_ph_centroid(
        targeted_search=True,
        target_search_dict={
            "target_mz_list": [200.0],
            "target_rt_list": [0.5],
            "mz_tolerance_ppm": 10,
            "rt_tolerance": 0.2,
        },
    )
    assert _apexes(host) == [(200.0, 0.5)]


def test_relative_threshold_uses_the_full_run_base_peak():
    """An early base peak still sets the cutoff for a later window."""
    data = pd.DataFrame(
        {
            "scan": [1, 2, 3],
            "mz": [200.0, 201.0, 202.0],
            "intensity": [10_000.0, 1.0, 50.0],
        }
    )
    scan_df = pd.DataFrame(
        {
            "scan": [1, 2, 3],
            "scan_time": [0.2, 0.8, 2.0],
            "ms_level": [1, 1, 1],
        }
    )
    host = _Host()
    host.parameters = LCMSParameters()
    host.parameters.lc_ms.verbose_processing = False
    host.parameters.lc_ms.ph_inten_min_rel = 0.1
    host.parameters.lc_ms.ph_inten_min_abs = 0.0
    host.parameters.lc_ms.peak_picking_time_range = (1.2, 10.0)
    host._ms_unprocessed = {1: data}
    host.scan_df = scan_df
    host.mass_features = {}
    host.find_mass_features_ph_centroid()
    assert host.mass_features == {}


def test_peak_picking_time_range_defaults_to_the_full_run():
    assert LiquidChromatographSetting().peak_picking_time_range is None


def test_reversed_window_is_rejected():
    host = _host(
        [(1, 200.0, 100.0)],
        [(1, 1.0, 1, 100.0)],
        (3.0, 1.2),
    )
    with pytest.raises(ValueError):
        host.find_mass_features_ph_centroid()


def test_profile_peak_picking_drops_apexes_outside_the_window():
    """Persistent homology uses the same window as centroid peak picking."""
    import numpy as np

    n_scans = 12
    n_bins = 15
    mz0 = 200.0
    bin_width = 0.01
    mz_rows, scan_rows, int_rows = [], [], []
    centers = (
        (2, 4, 1.2, 2.0e5),
        (9, 10, 1.2, 1.0e5),
    )
    for scan_i in range(n_scans):
        mz = mz0 + np.arange(n_bins) * bin_width
        intensity = np.full(n_bins, 20.0)
        for scan_c, bin_c, width, height in centers:
            rt_env = np.exp(-0.5 * ((scan_i - scan_c) / width) ** 2)
            start = max(0, int(bin_c) - 2)
            stop = min(n_bins, int(bin_c) + 3)
            bump = np.exp(-0.5 * ((np.arange(start, stop) - bin_c) / 1.0) ** 2)
            intensity[start:stop] += height * bump * rt_env
        mz_rows.append(mz)
        scan_rows.append(np.full(n_bins, scan_i + 1))
        int_rows.append(intensity)
    data = pd.DataFrame(
        {
            "mz": np.concatenate(mz_rows),
            "scan": np.concatenate(scan_rows).astype(np.int64),
            "intensity": np.concatenate(int_rows),
        }
    )
    scan_df = pd.DataFrame(
        {
            "scan": np.arange(1, n_scans + 1),
            "scan_time": np.arange(n_scans) * 0.25,
            "ms_level": 1,
            "bpc": 2.0e5,
        }
    )
    host = _Host()
    host.parameters = LCMSParameters()
    host.parameters.lc_ms.verbose_processing = False
    host.parameters.lc_ms.ph_inten_min_rel = 1e-4
    host.parameters.lc_ms.ph_persis_min_rel = 1e-4
    host.parameters.lc_ms.ph_inten_min_abs = 0.0
    host.parameters.lc_ms.ph_smooth_it = 0
    host.parameters.lc_ms.ph_smooth_radius_mz = 0
    host.parameters.lc_ms.ph_smooth_radius_scan = 1
    host.parameters.lc_ms.peak_picking_time_range = (1.2, None)
    host._ms_unprocessed = {1: data}
    host.scan_df = scan_df
    host.mass_features = {}
    raw = host._ms_unprocessed[1]
    host.find_mass_features_ph()
    assert host._ms_unprocessed[1] is raw
    assert host.mass_features
    assert all(feature.retention_time >= 1.2 for feature in host.mass_features.values())


def test_toml_loads_peak_picking_time_range(tmp_path):
    import tomlkit

    from corems.encapsulation.input.parameter_from_json import (
        load_and_set_toml_parameters_lcms,
    )

    path = tmp_path / "parameters.toml"
    path.write_text(
        tomlkit.dumps(
            {"LiquidChromatograph": {"peak_picking_time_range": [1.2, 30.0]}}
        ),
        encoding="utf-8",
    )

    class Holder:
        def __init__(self):
            self.parameters = LCMSParameters(use_defaults=True)

    loaded = Holder()
    load_and_set_toml_parameters_lcms(loaded, parameters_path=str(path))
    assert loaded.parameters.lc_ms.peak_picking_time_range == (1.2, 30.0)
