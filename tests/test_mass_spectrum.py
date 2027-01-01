import warnings
from types import SimpleNamespace

import pytest
from numpy import allclose, arange, array, copy, isfinite, isnan

from corems.encapsulation.constant import Labels
from corems.encapsulation.factory.parameters import MSParameters
from corems.mass_spectrum.calc.PeakPicking import PeakPicking
from corems.mass_spectrum.input.coremsHDF5 import ReadCoreMSHDF_MassSpectrum
from corems.mass_spectrum.input.numpyArray import (
    ms_from_array_centroid,
    ms_from_array_profile,
)
from corems.mass_spectrum.output.export import HighResMassSpecExport

# Tests for adpodization methods
def test_hamming(bruker_transient):
    """Test the creation of a mass spectrum object with the Hamming apodization method"""
    bruker_transient.set_processing_parameter(apodization_method='Hamming',
                                              number_of_truncations=0,
                                              number_of_zero_fills=1)        
    assert bruker_transient.parameters.apodization_method == "Hamming"                      
    mass_spectrum_obj = bruker_transient.get_mass_spectrum(plot_result=False, auto_process=False)
    mass_spectrum_obj.plot_mz_domain_profile()

def test_blackman(bruker_transient):
    """Test the creation of a mass spectrum object with the Blackman apodization method"""
    bruker_transient.set_processing_parameter(apodization_method='Blackman',
                                                number_of_truncations=0,
                                                number_of_zero_fills=1)
    assert bruker_transient.parameters.apodization_method == "Blackman"
    mass_spectrum_obj = bruker_transient.get_mass_spectrum(plot_result=False, auto_process=False)
    mass_spectrum_obj.plot_mz_domain_profile()

def xtest_fullsine(bruker_transient):
    """Test the creation of a mass spectrum object with the Full-Sine apodization method"""
    # This test is disabled because the Full-Sine apodization method is behaving strangely, see issue #163
    bruker_transient.set_processing_parameter(apodization_method='Full-Sine',
                                                number_of_truncations=0,
                                                number_of_zero_fills=1)
    assert bruker_transient.parameters.apodization_method == "Full-Sine"
    mass_spectrum_obj = bruker_transient.get_mass_spectrum(plot_result=False, auto_process=False)
    mass_spectrum_obj.plot_mz_domain_profile()

def test_kaiser(bruker_transient):
    """Test the creation of a mass spectrum object with the Kaiser apodization method"""
    bruker_transient.set_processing_parameter(apodization_method='Kaiser',
                                                number_of_truncations=0,
                                                number_of_zero_fills=1)
    assert bruker_transient.parameters.apodization_method == "Kaiser"
    mass_spectrum_obj = bruker_transient.get_mass_spectrum(plot_result=False, auto_process=False)
    mass_spectrum_obj.plot_mz_domain_profile()

# Tests for noise threshold methods (note that mass_spectrum_ftms is processed by log in the fixture, no need to test it)
def test_relative_abundance(bruker_transient, mass_spectrum_ftms):
    """Test the creation of a mass spectrum object with the relative abundance noise threshold method"""
    mass_spectrum_obj = bruker_transient.get_mass_spectrum(plot_result=False, auto_process=False)
    mass_spectrum_obj.settings.noise_threshold_method = "relative_abundance"
    mass_spectrum_obj.settings.noise_threshold_relative_abundance = 0.01
    mass_spectrum_obj.process_mass_spec()
    assert mass_spectrum_obj.settings.noise_threshold_method == "relative_abundance"
    assert len(mass_spectrum_obj) != len(mass_spectrum_ftms)

def test_absolute_abundance(bruker_transient, mass_spectrum_ftms):
    """Test the creation of a mass spectrum object with the absolute abundance noise threshold method"""
    mass_spectrum_obj = bruker_transient.get_mass_spectrum(plot_result=False, auto_process=False)
    mass_spectrum_obj.settings.noise_threshold_method = "absolute_abundance"
    mass_spectrum_obj.settings.noise_threshold_absolute_abundance = 20000000
    mass_spectrum_obj.process_mass_spec()
    assert mass_spectrum_obj.settings.noise_threshold_method == "absolute_abundance"
    assert len(mass_spectrum_obj) != len(mass_spectrum_ftms)

def test_signal_to_noise(bruker_transient, mass_spectrum_ftms):
    """Test the creation of a mass spectrum object with the signal to noise noise threshold method"""
    mass_spectrum_obj = bruker_transient.get_mass_spectrum(plot_result=False, auto_process=False)
    mass_spectrum_obj.settings.noise_threshold_method = "signal_noise"
    mass_spectrum_obj.settings.noise_threshold_min_s2n = 4
    mass_spectrum_obj.process_mass_spec()
    assert mass_spectrum_obj.settings.noise_threshold_method == "signal_noise"
    assert len(mass_spectrum_obj) != len(mass_spectrum_ftms)

def test_minima(bruker_transient, mass_spectrum_ftms):
    """Test the creation of a mass spectrum object with the minima noise threshold method"""
    mass_spectrum_obj = bruker_transient.get_mass_spectrum(plot_result=False, auto_process=False)
    mass_spectrum_obj.settings.noise_threshold_method = "minima"
    mass_spectrum_obj.settings.noise_threshold_min_std = 10
    mass_spectrum_obj.process_mass_spec()
    assert mass_spectrum_obj.settings.noise_threshold_method == "minima"
    assert len(mass_spectrum_obj) != len(mass_spectrum_ftms)


def _reload_noise_threshold_method(mass_spectrum, out_path):
    """Write a spectrum and return the noise method stored in the file."""
    HighResMassSpecExport(out_path, mass_spectrum, output_type="hdf5").save()
    parser = ReadCoreMSHDF_MassSpectrum(out_path.with_suffix(".hdf5"))
    try:
        loaded = parser.get_mass_spectrum(load_molecular_formula=False)
    finally:
        parser.close()
    return loaded.settings.noise_threshold_method


def test_noise_threshold_method_by_format(tmp_path):
    """by_format stays unset until use, then the concrete method can be read back."""
    assert MSParameters(use_defaults=True).mass_spectrum.noise_threshold_method == "by_format"
    assert "by_format" in MSParameters(use_defaults=True).mass_spectrum.noise_threshold_methods_implemented

    profile_abundance = [
        1, 1, 1, 1, 2, 5, 20, 80, 200, 500, 1000, 500, 200, 80, 20, 5, 2, 1, 1, 1, 1,
    ]
    profile_mz = [200 + i * 0.05 for i in range(len(profile_abundance))]
    profile = ms_from_array_profile(
        profile_mz, profile_abundance, "by-format-profile", auto_process=False
    )
    profile.parameters = MSParameters(use_defaults=True)
    assert profile.settings.noise_threshold_method == "by_format"
    profile.process_mass_spec()
    assert profile.settings.noise_threshold_method == "log"
    assert _reload_noise_threshold_method(profile, tmp_path / "by-format-profile") == "log"

    profile.settings.noise_threshold_method = "relative_abundance"
    assert profile._resolve_noise_threshold_method() == "relative_abundance"

    mz = [200.0, 200.1, 200.2]
    abundance = [1.0, 1000.0, 1.0]
    centroid = ms_from_array_centroid(
        mz,
        abundance,
        [1.0, 1.0, 1.0],
        [10.0, 10.0, 10.0],
        "by-format-centroid",
        auto_process=False,
    )
    centroid.parameters = MSParameters(use_defaults=True)
    assert centroid.settings.noise_threshold_method == "by_format"
    centroid.process_mass_spec()
    assert centroid.settings.noise_threshold_method == "relative_abundance"
    assert len(centroid) == 1
    assert centroid[0].mz_exp == 200.1
    assert (
        _reload_noise_threshold_method(centroid, tmp_path / "by-format-centroid")
        == "relative_abundance"
    )

# Tests for peak filtering methods
def test_mass_spectrum_filtering(mass_spectrum_ftms):
    """Test the filtering methods of the mass spectrum object"""
    og_peaks = len(mass_spectrum_ftms)

    # Test the filtering methods and check that the number of peaks has decreased each time
    mass_spectrum_ftms.filter_by_mz(200, 1000)
    assert len(mass_spectrum_ftms) < og_peaks
    mass_spectrum_ftms.reset_indexes()
    assert len(mass_spectrum_ftms) == og_peaks
    mass_spectrum_ftms.filter_by_abundance(0, 1000)
    assert len(mass_spectrum_ftms) < og_peaks
    mass_spectrum_ftms.reset_indexes()
    mass_spectrum_ftms.filter_by_max_resolving_power(2, 3)
    assert len(mass_spectrum_ftms) < og_peaks
    mass_spectrum_ftms.reset_indexes()
    mass_spectrum_ftms.filter_by_min_resolving_power(15, 3)
    assert len(mass_spectrum_ftms) < og_peaks
    mass_spectrum_ftms.reset_indexes()
    mass_spectrum_ftms.settings.noise_threshold_method = "absolute_abundance"
    mass_spectrum_ftms.settings.noise_threshold_absolute_abundance = 10000000
    mass_spectrum_ftms.filter_by_noise_threshold()
    assert len(mass_spectrum_ftms) < og_peaks

# Tests for mass spectrum properties
def test_mass_spectrum_properties(mass_spectrum_ftms):
    """Test the properties of the mass spectrum object"""
    res = mass_spectrum_ftms.get_mz_and_abundance_peaks_tuples()
    assert len(res) == len(mass_spectrum_ftms)
    mass_spectrum_ftms.get_masses_count_by_nominal_mass()
    mass_spectrum_ftms.resolving_power_calc(12, 1)


def _resolving_power_picker():
    picker = PeakPicking()
    picker.mspeaks_settings = SimpleNamespace(
        legacy_resolving_power=True,
        legacy_centroid_polyfit=False,
    )
    return picker


def _spectrum_edge_warnings(caught):
    needles = (
        "peak at low spectrum edge",
        "peak at high spectrum edge",
        "Zeroing the first 5 data points",
        "Zeroing the last 5 data points",
        "peak index minus adjacent to spectrum edge",
        "peak index plus adjacent to spectrum edge",
    )
    return [
        str(w.message)
        for w in caught
        if any(n in str(w.message) for n in needles)
    ]


def test_resolving_power_when_fwhm_is_measurable():
    """Interior and padded-edge peaks get finite RP; abundance is not mutated."""
    picker = _resolving_power_picker()
    cases = (
        (
            array([100.0, 100.1, 100.2, 100.3, 100.4]),
            array([0.0, 50.0, 100.0, 50.0, 0.0]),
            2,
            334.0,
        ),
        (
            100.0 + 0.1 * arange(10),
            array([0.0, 0.0, 0.0, 100.0, 50.0, 0.0, 10.0, 10.0, 10.0, 10.0]),
            3,
            None,
        ),
        (
            100.0 + 0.1 * arange(10),
            array([10.0, 10.0, 10.0, 10.0, 0.0, 50.0, 100.0, 50.0, 0.0, 0.0]),
            6,
            None,
        ),
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for massa, intes, apex, expected in cases:
            original = copy(intes)
            rp = picker.calculate_resolving_power(intes, massa, apex)
            assert isfinite(rp)
            assert rp > 0
            if expected is not None:
                assert allclose(rp, expected)
            assert allclose(intes, original)
    assert _spectrum_edge_warnings(caught) == []


def test_resolving_power_nan_when_fwhm_truncated():
    """Missing half-max on either side yields silent nan and does not zero abundance."""
    picker = _resolving_power_picker()
    cases = (
        (
            100.0 + 0.1 * arange(8),
            array([100.0, 50.0, 0.0, 10.0, 10.0, 10.0, 10.0, 10.0]),
            0,
        ),
        (
            100.0 + 0.1 * arange(8),
            array([10.0, 10.0, 10.0, 10.0, 10.0, 0.0, 50.0, 100.0]),
            7,
        ),
        (
            100.0 + 0.1 * arange(12),
            array(
                [80.0, 80.0, 80.0, 80.0, 80.0, 80.0, 100.0, 50.0, 0.0, 10.0, 10.0, 10.0]
            ),
            6,
        ),
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for massa, intes, apex in cases:
            original = copy(intes)
            rp = picker.calculate_resolving_power(intes, massa, apex)
            assert isnan(rp)
            assert allclose(intes, original)
    assert _spectrum_edge_warnings(caught) == []



def test_nominal_mass_indexes_match_peak_scan():
    """The array version of the nominal-mass index table matches the per-peak scan."""
    from corems.mass_spectrum.input.numpyArray import ms_from_array_centroid

    # peaks near nominal boundaries, so the +-0.1 overlay windows overlap
    mz = [200.02, 200.5, 200.95, 201.08, 201.4, 202.15, 203.0, 203.1, 204.999, 205.15]
    ms = ms_from_array_centroid(
        mz, [100.0] * len(mz), [1e5] * len(mz), [50.0] * len(mz), "nominal",
        polarity=-1, auto_process=False,
    )
    ms.settings.noise_threshold_method = "absolute_abundance"
    ms.settings.noise_threshold_absolute_abundance = 0
    ms.process_mass_spec()

    expected = {}
    for nominal in set(p.nominal_mz_exp for p in ms.mspeaks):
        indexes = list(ms.get_nominal_mass_indexes(nominal))
        expected[nominal] = (indexes[0], indexes[-1]) if indexes else (None, None)

    assert ms._dict_nominal_masses_indexes == expected
    assert ms.get_nominal_mz_first_last_indexes(201) == (expected[201][0], expected[201][1] + 1)


def test_array_max_matches_builtin():
    """_array_max returns what the builtin max returns, NaN cases included."""
    from corems.mass_spectra.calc.SignalProcessing import _array_max

    for values in (
        array([3.0, 9.5, -1.0]),
        array([4, 2, 7]),
        [1.0, 5.0, 2.0],
        array([1.0, float("nan"), 3.0]),
        array([float("nan"), 2.0]),
    ):
        got, want = _array_max(values), max(values)
        assert (got == want) or (isnan(got) and isnan(want))


def test_peak_bounds_searchsorted_matches_scan():
    """Peak start/end lookup: the searchsorted shortcut equals the per-apex scan."""
    import numpy as np

    from corems.mass_spectra.calc.SignalProcessing import _peak_bounds

    rng = np.random.default_rng(0)
    apex = np.sort(rng.choice(np.arange(5, 5000), 400, replace=False))
    # sorted starts/ends around each apex, including ties and an apex with no end after
    start = np.maximum.accumulate(apex - rng.integers(0, 6, apex.size))
    end = np.maximum.accumulate(apex + rng.integers(0, 6, apex.size))
    end[-1] = apex[-1] - 1
    end = np.maximum.accumulate(end)
    queries = np.concatenate([apex, [0, 2, 6000]])

    fast = _peak_bounds(queries, start, end)
    scan = _peak_bounds(queries, start, end, force_scan=True)
    assert fast == scan
    assert any(not found for found, _, _ in fast)


@pytest.mark.parametrize("legacy_polyfit", [False, True])
def test_apex_frequency_is_interpolated(legacy_polyfit):
    """The apex frequency is the vertex in frequency, not the apex sample (#302)."""
    true_apex = 300000.12
    freq = 300000.0 + 0.35 * arange(3, -4, -1)  # decreasing, as m/z increases
    mass = 1.5e8 / freq
    abund = 1000.0 - 800.0 * (freq - true_apex) ** 2
    picker = _resolving_power_picker()
    picker.mspeaks_settings.legacy_centroid_polyfit = legacy_polyfit

    picker.label = Labels.bruker_profile
    mz_only, _, abundance_only = picker.find_apex_fit_quadratic(mass, abund, None, 3)
    picker.label = Labels.bruker_frequency
    mz, apex_freq, abundance = picker.find_apex_fit_quadratic(mass, abund, freq, 3)

    assert abs(apex_freq - true_apex) < 1e-6
    # the frequency fit must not leak into the m/z centroid or the abundance
    assert (mz, abundance) == (mz_only, abundance_only)


@pytest.mark.parametrize("legacy_polyfit", [False, True])
@pytest.mark.parametrize("offset", [-0.3, 0.3])
def test_mz_centroid_is_kept_across_a_whole_number(offset, legacy_polyfit):
    """The centroid is kept when it and the apex datapoint are on either side
    of a whole-number m/z (#330)."""
    spacing = 0.006
    true_mz = 2341.0 - offset * spacing / 2
    # the apex datapoint is ``offset`` datapoints away, across 2341.0
    mass = true_mz + spacing * (arange(-3, 4) + offset)
    abund = 1000.0 - 100.0 * ((mass - true_mz) / spacing) ** 2
    picker = _resolving_power_picker()
    picker.mspeaks_settings.legacy_centroid_polyfit = legacy_polyfit
    picker.label = Labels.bruker_profile

    mz, _, abundance = picker.find_apex_fit_quadratic(mass, abund, None, 3)

    assert int(mass[3]) != int(true_mz)
    assert abs(mz - true_mz) < 1e-3 * spacing
    # the default fit also gives the height at the centroid
    expected = abund[3] if legacy_polyfit else 1000.0
    assert abundance == pytest.approx(expected, rel=1e-9)
