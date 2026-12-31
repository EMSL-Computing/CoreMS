"""Peak-metric filters on LC-MS mass features."""

from pathlib import Path

import numpy as np
import pytest

from corems.chroma_peak.factory.chroma_peak_classes import LCMSMassFeature
from corems.mass_spectra.factory.lc_class import LCMSBase


def _lcms():
    obj = LCMSBase(
        Path(__file__).resolve().parents[1] / "pyproject.toml",
        sample_name="peak_metric_filter",
    )
    obj.parameters.lc_ms.verbose_processing = False
    obj.parameters.lc_ms.remove_mass_features_by_peak_metrics = True
    return obj


def _feature(obj, mf_id, intensity, gaussian):
    feat = LCMSMassFeature(
        obj,
        mz=200.0 + mf_id,
        retention_time=1.0,
        intensity=float(intensity),
        apex_scan=10 + mf_id,
        id=mf_id,
    )
    feat._gaussian_similarity = gaussian
    obj.mass_features[mf_id] = feat
    return feat


def test_gaussian_similarity_property_reads_stored_score():
    obj = _lcms()
    feat = _feature(obj, 1, 2e5, 0.9)

    assert feat.gaussian_similarity == 0.9

    feat._gaussian_similarity = None
    assert feat.gaussian_similarity is None

    feat._gaussian_similarity = np.nan
    assert np.isnan(feat.gaussian_similarity)


def test_gaussian_similarity_greater_than_keeps_only_scores_above_threshold():
    obj = _lcms()
    _feature(obj, 1, 2e5, 0.9)
    _feature(obj, 2, 2e5, 0.7)
    _feature(obj, 3, 2e5, 0.6)
    _feature(obj, 4, 2e5, np.nan)
    _feature(obj, 5, 2e5, None)
    obj.parameters.lc_ms.mass_feature_attribute_filter_dict = {
        "gaussian_similarity": {"value": 0.7, "operator": ">"}
    }

    obj._remove_mass_features_by_peak_metrics()

    assert set(obj.mass_features) == {1}


def test_intensity_and_gaussian_similarity_filters_keep_intersection():
    obj = _lcms()
    # (id, intensity, gaussian): only id 1 is above both thresholds.
    _feature(obj, 1, 2e5, 0.9)
    _feature(obj, 2, 1e5, 0.9)
    _feature(obj, 3, 2e5, 0.7)
    _feature(obj, 4, 5e4, 0.9)
    _feature(obj, 5, 2e5, np.nan)
    obj.parameters.lc_ms.mass_feature_attribute_filter_dict = {
        "intensity": {"value": 1e5, "operator": ">"},
        "gaussian_similarity": {"value": 0.7, "operator": ">"},
    }

    obj._remove_mass_features_by_peak_metrics()

    assert set(obj.mass_features) == {1}


def test_unknown_peak_metric_attribute_raises():
    obj = _lcms()
    _feature(obj, 1, 2e5, 0.9)
    _feature(obj, 2, 2e5, 0.2)
    obj.parameters.lc_ms.mass_feature_attribute_filter_dict = {
        "not_a_real_attribute": {"value": 0.1, "operator": ">"}
    }

    with pytest.raises(ValueError, match="not_a_real_attribute"):
        obj._remove_mass_features_by_peak_metrics()

    assert set(obj.mass_features) == {1, 2}


def test_empty_mass_features_skip_peak_metric_filter():
    obj = _lcms()
    obj.parameters.lc_ms.mass_feature_attribute_filter_dict = {
        "gaussian_similarity": {"value": 0.7, "operator": ">"}
    }

    obj.add_peak_metrics()
    obj._remove_mass_features_by_peak_metrics()
    obj.add_peak_metrics(induced_features=True)
    obj._remove_mass_features_by_peak_metrics(induced_features=True)

    assert obj.mass_features == {}
    assert obj.induced_mass_features == {}


def test_add_peak_metrics_requires_eic_when_features_exist():
    obj = _lcms()
    _feature(obj, 1, 2e5, 0.9)

    with pytest.raises(ValueError, match="EIC data"):
        obj.add_peak_metrics()
