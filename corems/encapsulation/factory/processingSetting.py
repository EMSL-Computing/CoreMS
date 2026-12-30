__author__ = "Yuri E. Corilo"
__date__ = "Jul 02, 2019"

import dataclasses
from copy import deepcopy
import os
from typing import List, Dict, TypeVar

from corems.encapsulation.constant import Atoms, Labels

_SettingsT = TypeVar("_SettingsT")


def _copy_settings(settings: _SettingsT) -> _SettingsT:
    """Copy all init fields before replacing a settings dataclass."""
    init_values = {
        field.name: deepcopy(getattr(settings, field.name))
        for field in dataclasses.fields(settings)
        if field.init
    }
    return dataclasses.replace(settings, **init_values)


# Field metadata: omit from JSON/TOML parameter export (in-memory back-compat only).
LEGACY_PARAMETER = "legacy"


def legacy_field(default, **kwargs):
    """``dataclasses.field`` that marks a setting as legacy (not exported).

    Use for in-memory / back-compat aliases that must not appear in
    parameter JSON/TOML when settings are dumped. Export paths should use
    :func:`settings_to_export_dict` (or equivalent) so this metadata is honored.
    """
    metadata = dict(kwargs.pop("metadata", {}) or {})
    metadata[LEGACY_PARAMETER] = True
    return dataclasses.field(default=default, metadata=metadata, **kwargs)


def settings_to_export_dict(settings_obj) -> dict:
    """Serialize settings for parameter export; skip fields marked legacy.

    Fields defined with :func:`legacy_field` (metadata
    ``LEGACY_PARAMETER=True``) are omitted. Used by LCMS parameter dump so
    old annotation knobs on ``LiquidChromatographSetting`` are not rewritten
    into TOML/JSON after migration to ``spectral_similarity_search``.
    """
    if not dataclasses.is_dataclass(settings_obj) or isinstance(settings_obj, type):
        return dict(getattr(settings_obj, "__dict__", {}))
    out = {}
    for f in dataclasses.fields(settings_obj):
        if f.metadata.get(LEGACY_PARAMETER, False):
            continue
        out[f.name] = getattr(settings_obj, f.name)
    return out


def validate_used_atoms_keys(used_atoms):
    """Validate that usedAtoms keys are element symbols, not rare isotopes.

    Molecular formula search treats each usedAtoms key as a monoisotopic
    (most-abundant) element. Heavy isotopologues (e.g. 13C, 54Fe, 37Cl) are
    produced later by isotopologue expansion of mono formulas, not by listing
    rare-isotope labels in usedAtoms. Membership in ``Atoms.isotopes`` does
    not mean the element is ready to search: each key still needs a valence
    in ``used_atom_valences`` (typically copied from ``Atoms.atoms_covalence``),
    or DBE calculation can fail.

    Parameters
    ----------
    used_atoms : dict
        Mapping of atom symbol to (min, max) count range.

    Raises
    ------
    ValueError
        If any key is not a mono element symbol (key of Atoms.isotopes).
    TypeError
        If used_atoms is not a mapping.
    """
    if used_atoms is None:
        return
    if not hasattr(used_atoms, "keys"):
        raise TypeError(
            "usedAtoms must be a dict of element symbols to (min, max) ranges"
        )
    invalid = [k for k in used_atoms.keys() if k not in Atoms.isotopes]
    if invalid:
        raise ValueError(
            "usedAtoms keys must be element symbols (e.g. Fe, C, Cl), "
            "not specific isotope labels (e.g. 54Fe, 13C, 37Cl). "
            f"Invalid key(s): {invalid}. "
            "Heavy isotopologues are generated from mono formulas during search."
        )


@dataclasses.dataclass
class TransientSetting:
    """Transient processing settings class

    Attributes
    ----------
    implemented_apodization_function : tuple
        Available apodization functions
    apodization_method : str
        Apodization function to use. Hanning is a good default for Fourier transform magnitude mode.
        For absorption mode processing, Half-Sine or Half-Kaiser may be more appropriate.
    number_of_truncations : int
        How many times to truncate the transient prior to Fourier transform
    number_of_zero_fills : int
        How many times to zero fille the transient prior to Fourier transform.
    next_power_of_two : bool
        If True, zero fill to the next power of two after the new length of len(transient)+(number_of_zero_fills*len(transient)).
    kaiser_beta : float
        Beta parameter for Kaiser or Half-Kaiser apodisation function. 0 is rectangular,  5 is similar to Hamming,
        6 is similar to hanning, and 8.6 is similar to Blackman (from numpy docs)

    """

    implemented_apodization_function: tuple = (
        "Hamming",
        "Hanning",
        "Blackman",
        "Full-Sine",
        "Half-Sine",
        "Kaiser",
        "Half-Kaiser",
        "Rectangle",
    )
    apodization_method: str = "Hanning"
    number_of_truncations: int = 0
    number_of_zero_fills: int = 1
    next_power_of_two: bool = False
    kaiser_beta: float = 8.6

    def __post_init__(self):
        # enforce datatype
        for field in dataclasses.fields(self):
            value = getattr(self, field.name)
            if not isinstance(value, field.type):
                value = field.type(value)
                setattr(self, field.name, value)


@dataclasses.dataclass
class DataInputSetting:
    """Data input settings class

    Attributes
    ----------
    header_translate : dict
        Dictionary with the header labels to be translated to the corems labels. For example, {'m/z':'m/z', 'Resolving Power':'Resolving Power', 'Abundance':'Abundance' , 'S/N':'S/N'}
    """

    # add to this dict the VALUES to match your labels, THE ORDER WON"T MATTER
    # "column_translate" : {"m/z":"m/z", "Resolving Power":"Resolving Power", "Abundance":"Abundance" , "S/N":"S/N"}
    header_translate: dict = dataclasses.field(default_factory=dict)

    def __post_init__(self):
        self.header_translate = {
            "m/z": Labels.mz,
            "mOz": Labels.mz,
            "Mass": Labels.mz,
            "Resolving Power": Labels.rp,
            "Res.": Labels.rp,
            "resolution": Labels.rp,
            "Intensity": Labels.abundance,
            "Peak Height": Labels.abundance,
            "I": Labels.abundance,
            "Abundance": Labels.abundance,
            "abs_abu": Labels.abundance,
            "Signal/Noise": Labels.s2n,
            "S/N": Labels.s2n,
            "sn": Labels.s2n,
        }

    def add_mz_label(self, label):
        """Add a label to the header_translate dictionary to be translated to the corems label for mz."""
        self.header_translate[label] = Labels.mz

    def add_peak_height_label(self, label):
        """Add a label to the header_translate dictionary to be translated to the corems label for peak height."""

        self.header_translate[label] = Labels.abundance

    def add_sn_label(self, label):
        """Add a label to the header_translate dictionary to be translated to the corems label for signal to noise."""
        self.header_translate[label] = Labels.s2n

    def add_resolving_power_label(self, label):
        """Add a label to the header_translate dictionary to be translated to the corems label for resolving power."""
        self.header_translate[label] = Labels.rp


@dataclasses.dataclass
class LiquidChromatographSetting:
    """Liquid chromatograph processing settings class

    Attributes
    ----------
    scans : list or tuple, optional
        List of select scan to average or a tuple containing the range to average.
        Default is (-1, -1).
    eic_tolerance_ppm : float, optional
        Mass tolerance in ppm for extracted ion chromatogram peak detection.
        Default is 5.
    correct_eic_baseline : bool, optional
        If True, correct the baseline of the extracted ion chromatogram.
        Default is True.
    smooth_window : int, optional
        Window size for smoothing the ion chromatogram (extracted or total).
        Default is 5.
    smooth_method : str, optional
        Smoothing method to use. See implemented_smooth_method for options.
        Default is 'savgol'.
    implemented_smooth_method : tuple, optional
        Smoothing methods that can be implemented.
        Default is ('savgol', 'hanning', 'blackman', 'bartlett', 'flat', 'boxcar').
    savgol_pol_order : int, optional
        Polynomial order for Savitzky-Golay smoothing.
        Default is 2.
    consecutive_scan_min : int, optional
        Minimum number of consecutive scans to consider for peak detection.
        Default is 0 for backwards compatibility, but a value of 3 is recommended.
    peak_height_max_percent : float, optional
        1-100 % used for baseline detection use 0.1 for second_derivative and 10 for other methods.
        Default is 10.
    peak_max_prominence_percent : float, optional
        1-100 % used for baseline detection.
        Default is 1.
    peak_derivative_threshold : float, optional
        Threshold for defining derivative crossing.
        Default is 0.0005.
    min_peak_datapoints : float, optional
        minimum data point to define a chromatografic peak.
        Default is 5.
    noise_threshold_method : str, optional
        Method for detecting noise threshold.
        Default is 'manual_relative_abundance'.
    noise_threshold_methods_implemented : tuple, optional
        Methods for detected noise threshold that can be implemented.
        Default is ('auto_relative_abundance', 'manual_relative_abundance', 'second_derivative').
    peak_height_min_percent : float, optional
        0-100 % used for peak detection.
        Default is 0.1.
    eic_signal_threshold : float, optional
        0-100 % used for extracted ion chromatogram peak detection.
        Default is 0.01.
    eic_buffer_time : float, optional
        Buffer time to add to the start and end of the plot of the extracted ion chromatogram, in minutes.
        Default is 1.5.
    dispersity_index_window : float, optional
        Dispersity index window size, in minutes.
        Default is 3.0.
    noise_window_factor : float, optional
        Factor to determine noise estimation window size relative to peak width.
        Larger values use wider windows for noise estimation.
        For example, a value of 2.0 uses a window size equal to twice the peak width
        (depending on it's start and end scans) on each side.
        Called within the LCMSMassFeature.calc_noise_score() method.
        Default is 2.0.
    remove_redundant_mass_features : bool, optional
        If True, remove redundant mass features that are likely contaminants based on
        their m/z values and scan frequency.
        Especially useful for HILIC data where signals do not return to baseline between peaks
        or for data with significant background noise.
        Called within the LC_Calculations.find_mass_features() method.
        Default is False.
    redundant_scan_frequency_min : float, optional
        Minimum fraction of scans that must contain the m/z to be considered a likely
        noise/contaminant when using remove_redundant_mass_features.
        Default is 0.1 (10% of scans).
    redundant_feature_retain_n : int, optional
        Number of features to retain in each group when using remove_redundant_mass_features.
        Default is 3.
    remove_mass_features_by_peak_metrics : bool, optional
        If True, remove mass features based on their peak metrics such as S/N, Gaussian similarity,
        dispersity index, and noise score.
        Called within the LC_Calculations.add_peak_metrics() method.
        Default is False.
    mass_feature_attribute_filter_dict : dict, optional
        Dictionary specifying filtering criteria for mass feature attributes.
        Each key is an attribute name, and each value is a dict with 'value' and 'operator' keys.

        Structure: {attribute_name: {'value': threshold, 'operator': comparison}}

        Available operators:
        - '>' or 'greater': Keep features where attribute > threshold
        - '<' or 'less': Keep features where attribute < threshold
        - '>=' or 'greater_equal': Keep features where attribute >= threshold
        - '<=' or 'less_equal': Keep features where attribute <= threshold

        Examples:
        {
            'noise_score_max': {'value': 0.5, 'operator': '>'},  # Keep if noise_score_max > 0.5
            'dispersity_index': {'value': 0.1, 'operator': '<'},  # Keep if dispersity_index < 0.1
            'gaussian_similarity': {'value': 0.7, 'operator': '>='}  # Keep if gaussian_similarity >= 0.7
        }

        Available attributes include: 'noise_score', 'noise_score_min', 'noise_score_max',
        'gaussian_similarity', 'tailing_factor', 'dispersity_index', 'half_height_width', 'intensity'.
        Default is {"noise_score_max": {"value": 0.8, "operator": ">="},"noise_score_min": {"value": 0.5, "operator": ">="}},
    peak_picking_method : str, optional
        Peak picking method to use. See implemented_peak_picking_methods for options.
        Default is 'by_format', which selects persistent homology when all scans
        at the requested MS level are profile and centroided persistent
        homology when all are centroid, then stores the concrete method on
        this setting so saved parameters record what was used.
    implemented_peak_picking_methods : tuple, optional
        Peak picking methods that can be implemented.
        Default is ('by_format', 'persistent homology', 'centroided_persistent_homology').
    peak_picking_time_range : tuple of float or None, optional
        Inclusive retention-time window for untargeted peak picking, in minutes,
        ``(start, end)``. ``None`` uses the whole run. Either bound may be
        ``None`` or infinite to leave that side open. Peak picking includes
        one scan at the same MS level on each side of the window, then drops
        features whose apex is outside the window. Targeted search ignores
        this window. Loaded spectra and the scan table are left unchanged.
        Default is None.
    ph_smooth_it : int, optional
        Number of iterations to use for smoothing prior to finding mass features.
        Used only for "persistent homology" peak picking method.
        Called within the PHCalculations.find_mass_features_ph() method.
        Default is 1.
    ph_smooth_radius_mz : int, optional
        Radius in m/z steps (not daltons) for smoothing prior to finding mass features.
        Used only for "persistent homology" peak picking method.
        Called within the PHCalculations.find_mass_features_ph() method.
        Default is 0.
    ph_smooth_radius_scan : int, optional
        Radius in scan steps for smoothing prior to finding mass features.
        Used only for "persistent homology" peak picking method.
        Called within the PHCalculations.find_mass_features_ph() method.
        Default is 1.
    ph_inten_min_rel : float, optional
        Relative minimum intensity for persistent-homology peak picking.
        The cutoff is this fraction of the maximum base-peak intensity
        (``scan_df.bpc``) at the MS level being picked, or ``ph_inten_min_abs``,
        whichever is larger.
        Applied to profile and centroid data, including targeted search.
        Default is 0.001.
    ph_persis_min_rel : float, optional
        Relative minimum persistence for retaining profile mass features.
        The cutoff is this fraction of the same base-peak maximum used for
        ``ph_inten_min_rel``. Should be greater than or equal to ``ph_inten_min_rel``.
        Applied after persistent homology on profile data, including targeted search.
        Centroid features use intensity as persistence and are not filtered again.
        Default is 0.001.
    ph_inten_min_abs : float, optional
        Absolute minimum intensity for points that enter persistent homology.
        Applied with ``ph_inten_min_rel`` on profile and centroid data, including
        targeted search. The relative floor is a fraction of the maximum
        base-peak intensity at the MS level being picked.
        0 disables the absolute floor. Default is 0.0.
    mass_feature_cluster_mz_tolerance_rel : float, optional
        Relative m/z tolerance to use for clustering mass features.
        Used for both "persistent homology" and "centroided_persistent_homology"
        peak picking methods.
        Called with the PHCalculations.cluster_mass_features() and the
        LCCalculations.deconvolute_ms1_mass_features() methods.
        Default is 5e-6 (5 ppm).
    mass_feature_cluster_rt_tolerance : float, optional
        Retention time tolerance to use for clustering mass features, in minutes.
        Used for both "persistent homology" and "centroided_persistent_homology"
        peak picking methods.
        Called with the PHCalculations.cluster_mass_features() and the
        LCCalculations.deconvolute_ms1_mass_features() methods.
        Default is 0.3.
    ms1_scans_to_average : int, optional
        Number of MS1 scans to average for mass-feature associated m/zs.
        Called within the LCMSBase.add_associated_ms1() method.
        Default is 1.
    ms1_deconvolution_corr_min : float, optional
        Minimum correlation to use for deconvoluting MS1 mass features.
        Called within the LCCalculations.deconvolute_ms1_mass_features() method.
        Default is 0.8.
    ms2_dda_rt_tolerance : float, optional
        Retention time tolerance to use for associating MS2 spectra to mass features, in minutes.
        Called within the LCMSBase.add_associated_ms2_dda() method.
        Default is 0.15.
    ms2_dda_mz_tolerance : float, optional
        Mass tolerance to use for associating MS2 spectra to mass features.
        Called within the LCMSBase.add_associated_ms2_dda() method.
        Default is 0.05.
    ms2_min_fe_score : float, optional
        Minimum flash entropy for retaining MS2 annotations.
        Legacy; prefer ``mass_spectrum["ms2"].spectral_similarity_search.ms2_min_fe_score``.
        Default is 0.2.
    search_as_lipids : bool, optional
        Legacy lipid-search flag; prefer ``mass_spectrum["ms2"].spectral_similarity_search``.
        Default is False.
    include_fragment_types : bool, optional
        Legacy fragment-type flag; prefer ``mass_spectrum["ms2"].spectral_similarity_search``.
        Default is False.
    export_profile_spectra : bool, optional
        If True, export profile spectra data.
        Default is False.
    export_eics : bool, optional
        If True, export extracted ion chromatograms.
        Default is True.
    export_unprocessed_ms1 : bool, optional
        If True, export unprocessed MS1 data.
        Default is False.
    export_only_relevant_mass_spectra : bool, optional
        If True, export only mass spectra associated with detected mass features:
        specifically the apex MS1 scan for each mass feature and the best MS2 scan
        for each mass feature (if available). If False, export all mass spectra.
        This parameter reduces HDF5 file size by excluding non-feature spectra.
        Default is False (backwards compatible - exports all spectra).
    verbose_processing : bool, optional
        If True, print verbose processing information.
        Default is True.
    """

    scans: list | tuple = (-1, -1)

    # Parameters used for generating EICs and performing 1D peak picking and EIC/TIC smoothing
    eic_tolerance_ppm: float = 5
    correct_eic_baseline = True
    smooth_window: int = 5
    smooth_method: str = "savgol"
    implemented_smooth_method: tuple = (
        "savgol",
        "hanning",
        "blackman",
        "bartlett",
        "flat",
        "boxcar",
    )
    savgol_pol_order: int = 2
    consecutive_scan_min: int = 0
    peak_height_max_percent: float = 10
    peak_max_prominence_percent: float = 1
    peak_derivative_threshold: float = 0.0005
    min_peak_datapoints: float = 5
    noise_threshold_method: str = "manual_relative_abundance"
    noise_threshold_methods_implemented: tuple = (
        "auto_relative_abundance",
        "manual_relative_abundance",
        "second_derivative",
    )
    peak_height_min_percent: float = 0.1
    eic_signal_threshold: float = 0.01
    eic_buffer_time = 1.5
    dispersity_index_window: float = 3.0  # minutes
    noise_window_factor: float = 2.0  # times the peak width for detemining SN for EIC

    # Parameters used for filtering mass features after peak picking
    remove_redundant_mass_features: bool = False
    redundant_scan_frequency_min: float = 0.1
    redundant_feature_retain_n: int = 3
    remove_mass_features_by_peak_metrics: bool = False
    # note that this is a dictionary of dictionaries and set in __post_init__ instead of here
    mass_feature_attribute_filter_dict: Dict = dataclasses.field(default_factory=dict)

    # Parameters used for 2D peak picking
    peak_picking_method: str = "by_format"
    peak_picking_time_range: tuple | None = None
    implemented_peak_picking_methods: tuple = (
        "by_format",
        "persistent homology",
        "centroided_persistent_homology",
    )

    # Parameters used in persistent homology calculations
    ph_smooth_it = 1
    ph_smooth_radius_mz = 0
    ph_smooth_radius_scan = 1
    ph_inten_min_rel = 0.001
    ph_persis_min_rel = 0.001
    ph_inten_min_abs: float = 0.0

    # Parameters used to cluster mass features
    mass_feature_cluster_mz_tolerance_rel: float = 5e-6
    mass_feature_cluster_rt_tolerance: float = 0.3

    # Parameters used in associating MS1 and MS2 spectra to LCMS mass features and deconvoluting MS1 mass features
    ms1_scans_to_average: int = 1
    ms1_deconvolution_corr_min: float = 0.8
    ms2_dda_rt_tolerance: float = 0.15
    ms2_dda_mz_tolerance: float = 0.05

    # Legacy MS2 spectral annotation aliases (not exported; prefer MSParameters.spectral_similarity_search)
    ms2_min_fe_score: float = legacy_field(0.2)
    search_as_lipids: bool = legacy_field(False)
    include_fragment_types: bool = legacy_field(False)

    # Parameters used for saving the data
    export_profile_spectra: bool = False
    export_eics: bool = True
    export_unprocessed_ms1: bool = False
    export_only_relevant_mass_spectra: bool = False

    # Parameters used for verbose processing
    verbose_processing: bool = True

    def __post_init__(self):
        # Set default values for mass_feature_attribute_filter_dict if empty
        if not self.mass_feature_attribute_filter_dict:
            self.mass_feature_attribute_filter_dict = {
                "noise_score_max": {"value": 0.8, "operator": ">="},
                "noise_score_min": {"value": 0.5, "operator": ">="},
            }

        # enforce datatype
        for field in dataclasses.fields(self):
            value = getattr(self, field.name)
            if not isinstance(value, field.type):
                value = field.type(value)
                setattr(self, field.name, value)


@dataclasses.dataclass
class SpectralSimilaritySearchSettings:
    """Parameters for using spectral similarity to search spectra against a library of reference spectra (including within molecular networking).

    Lives on :class:`~corems.encapsulation.factory.parameters.MSParameters`
    as ``spectral_similarity_search`` (e.g. ``lcms.parameters.mass_spectrum["ms2"].spectral_similarity_search``).

    Not used for MS2 *molecular formula* search
    (``mass_spectrum[key].molecular_search``).
    """

    # --- FlashEntropy library build (intensity normalize always on) ---
    max_ms2_tolerance_in_da: float = 0.01
    max_indexed_mz: float = 3000.0
    precursor_ions_removal_da: float | None = None
    noise_threshold: float = 0.0

    # --- Annotation ---
    ms2_min_fe_score: float = 0.2
    include_fragment_types: bool = False
    search_as_lipids: bool = False
    peak_sep_da: float | None = None

    # --- Molecular networking ---
    search_type: str = "open"
    additional_similarities: list = dataclasses.field(
        default_factory=lambda: ["cosine"]
    )
    similarity_thresholds: dict = dataclasses.field(default_factory=dict)
    ms1_tolerance_da: float | None = None
    ms2_tolerance_da: float | None = None
    entropy_threshold_low: float | None = None
    library_similarity_threshold: float = 0.3
    hydrate_library_similarities: bool = False

    def __post_init__(self):
        if self.additional_similarities is not None:
            self.additional_similarities = list(self.additional_similarities)
        if self.similarity_thresholds is not None:
            self.similarity_thresholds = dict(self.similarity_thresholds)

    @property
    def min_ms2_difference_in_da(self) -> float:
        """Minimum peak separation (Da); always ``2 * max_ms2_tolerance_in_da``."""
        return 2.0 * float(self.max_ms2_tolerance_in_da)

    def copy(self) -> "SpectralSimilaritySearchSettings":
        """Return a copy with mutable list/dict fields isolated."""
        return _copy_settings(self)

    def as_fe_kwargs(self) -> dict:
        """FlashEntropy library-build kwargs (historical ``fe_kwargs`` shape)."""
        return {
            "min_ms2_difference_in_da": self.min_ms2_difference_in_da,
            "max_ms2_tolerance_in_da": self.max_ms2_tolerance_in_da,
            "max_indexed_mz": self.max_indexed_mz,
            "precursor_ions_removal_da": self.precursor_ions_removal_da,
            "noise_threshold": self.noise_threshold,
        }

    @property
    def resolved_peak_sep_da(self) -> float:
        """Peak separation (Da) for annotation search."""
        if self.peak_sep_da is not None:
            return float(self.peak_sep_da)
        return float(self.min_ms2_difference_in_da)


@dataclasses.dataclass
class MassSpectrumSetting:
    """Mass spectrum processing settings class

    Attributes
    ----------
    noise_threshold_method : str, optional
        Method for detecting noise threshold. Default is 'by_format', which
        selects 'log' for a profile spectrum and 'relative_abundance' for
        a centroid spectrum, then stores that concrete method on this
        setting so saved parameters record what was used.
    noise_threshold_methods_implemented : tuple, optional
        Methods for detected noise threshold that can be implemented. Default is ('by_format', 'minima', 'signal_noise', 'relative_abundance', 'absolute_abundance', 'log').
    noise_threshold_min_std : int, optional
        Minumum value for noise thresholding when using 'minima' noise threshold method. Default is 6.
    noise_threshold_min_s2n : float, optional
        Minimum value for noise thresholding when using 'signal_noise' noise threshold method. Default is 4.
    noise_threshold_min_relative_abundance : float, optional
        Minimum value for noise thresholding when using 'relative_abundance' noise threshold method. Note that this is a percentage value. Default is 6 (6%).
    noise_threshold_absolute_abundance : float, optional
        Minimum value for noise thresholding when using 'absolute_abundance' noise threshold method. Default is 1_000_000.
    noise_threshold_log_nsigma : int, optional
        Number of standard deviations to use when using 'log' noise threshold method. Default is 6.
    noise_threshold_log_nsigma_corr_factor : float, optional
        Correction factor for log noise threshold method. Default is 0.463.
    noise_threshold_log_nsigma_bins : int, optional
        Number of bins to use for histogram when using 'log' noise threshold method. Default is 500.
    noise_min_mz : float, optional
        Minimum m/z to use for noise thresholding. Default is 50.0.
    noise_max_mz : float, optional
        Maximum m/z to use for noise thresholding. Default is 1200.0.
    min_picking_mz : float, optional
        Minimum m/z to use for peak picking. Default is 50.0.
    max_picking_mz : float, optional
        Maximum m/z to use for peak picking. Default is 1200.0.
    picking_point_extrapolate : int, optional
        How many data points (in each direction) to extrapolate the mz axis and 0 pad the abundance axis. Default is 3.
        Recommend not changing this value unless necessary.
    calib_minimize_method : str, optional
        Minimization method to use for calibration. Default is 'Powell'.
    calib_pol_order : int, optional
        Polynomial order to use for calibration. Default is 2.
    max_calib_ppm_error : float, optional
        Maximum ppm error to use for calibration. Default is 1.0.
    min_calib_ppm_error : float, optional
        Minimum ppm error to use for calibration. Default is -1.0.
    calib_sn_threshold : float, optional
        Signal to noise threshold to use for calibration. Default is 2.0.
    calibration_ref_match_method: string, optional
        Method for matching reference masses with measured masses for recalibration. Default is 'legacy'.
    calibration_ref_match_tolerance: float, optional
        If using the new method for calibration reference mass matching, this tolerance is the initial matching tolerance. Default is 0.003
    do_calibration : bool, optional
        If True, perform calibration. Default is True.
    verbose_processing : bool, optional
        If True, print verbose processing information. Default is True.
    """

    noise_threshold_method: str = "by_format"

    noise_threshold_methods_implemented: tuple = (
        "by_format",
        "minima",
        "signal_noise",
        "relative_abundance",
        "absolute_abundance",
        "log",
    )

    noise_threshold_min_std: int = 6  # when using 'minima' method

    noise_threshold_min_s2n: float = 4  # when using 'signal_noise' method

    noise_threshold_min_relative_abundance: float = (
        6  # from 0-100, when using 'relative_abundance' method
    )

    noise_threshold_absolute_abundance: float = (
        1_000_000  # when using 'absolute_abundance' method
    )

    noise_threshold_log_nsigma: int = 6  # when using 'log' method
    noise_threshold_log_nsigma_corr_factor: float = 0.463  # mFT is 0.463, aFT is 1.0
    noise_threshold_log_nsigma_bins: int = 500  # bins for the histogram for the noise

    noise_min_mz: float = 50.0
    noise_max_mz: float = 1200.0

    min_picking_mz: float = 50.0
    max_picking_mz: float = 1200.0

    # How many data points (in each direction) to extrapolate the mz axis and 0 pad the abundance axis
    # This will fix peak picking at spectrum limit issues
    #  0 to keep normal behaviour, typical value 3 to fix
    picking_point_extrapolate: int = 3

    calib_minimize_method: str = "Powell"
    calib_pol_order: int = 2
    max_calib_ppm_error: float = 1.0
    min_calib_ppm_error: float = -1.0
    calib_sn_threshold: float = 2.0
    calibration_ref_match_method: str = "merged"
    calibration_ref_match_method_implemented: tuple = ("legacy", "merged")
    calibration_ref_match_tolerance: float = 0.003
    calibration_ref_match_std_raw_error_limit: float = 1.5
    # calib_ref_mzs: list = [0]

    do_calibration: bool = True
    verbose_processing: bool = True

    def __post_init__(self):
        # enforce datatype
        for field in dataclasses.fields(self):
            value = getattr(self, field.name)
            if not isinstance(value, field.type):
                value = field.type(value)
                setattr(self, field.name, value)


@dataclasses.dataclass
class MassSpecPeakSetting:
    """Mass spectrum peak processing settings class

    Attributes
    ----------
    kendrick_base : Dict, optional
        Dictionary specifying the elements and their counts in the Kendrick base.
        Defaults to {'C': 1, 'H': 2}.
    kendrick_rounding_method : str, optional
        Method for calculating the nominal Kendrick mass. Valid values are 'floor', 'ceil', or 'round'.
        Defaults to 'floor'.
    implemented_kendrick_rounding_methods : tuple
        Tuple of valid rounding methods for calculating the nominal Kendrick mass.
        Defaults to ('floor', 'ceil', 'round').
    peak_derivative_threshold : float, optional
        Threshold for defining derivative crossing. Should be a value between 0 and 1.
        Defaults to 0.0.
    peak_min_prominence_percent : float, optional
        Minimum prominence percentage used for peak detection. Should be a value between 1 and 100.
        Defaults to 0.1.
    min_peak_datapoints : float, optional
        Minimum number of data points used for peak detection. Should be a value between 0 and infinity.
        Defaults to 5.
    peak_max_prominence_percent : float, optional
        Maximum prominence percentage used for baseline detection. Should be a value between 1 and 100.
        Defaults to 0.1.
    peak_height_max_percent : float, optional
        Maximum height percentage used for baseline detection. Should be a value between 1 and 100.
        Defaults to 10.
    legacy_resolving_power : bool, optional
        Flag indicating whether to use the legacy (CoreMS v1) resolving power calculation.
        Defaults to True.
    legacy_centroid_polyfit : bool, optional
        Use legacy (numpy polyfit) to fit centroid
        Default false.
    """

    kendrick_base: Dict = dataclasses.field(default_factory=dict)

    kendrick_rounding_method: str = "floor"  # 'floor', 'ceil' or 'round' are valid methods for calculating nominal kendrick mass

    implemented_kendrick_rounding_methods: tuple = ("floor", "ceil", "round")

    peak_derivative_threshold: float = 0.0  # define derivative crossing threshould 0-1

    peak_min_prominence_percent: float = 0.1  # 1-100 % used for peak detection

    min_peak_datapoints: float = 5  # 0-inf used for peak detection

    peak_max_prominence_percent: float = 0.1  # 1-100 % used for baseline detection

    peak_height_max_percent: float = 10  # 1-100 % used for baseline detection

    legacy_resolving_power: bool = (
        True  # Use the legacy (CoreMS v1) resolving power calculation (True)
    )

    legacy_centroid_polyfit: bool = False

    def __post_init__(self):
        # default to CH2
        if not self.kendrick_base:
            self.kendrick_base = {"C": 1, "H": 2}
        # enforce datatype
        for field in dataclasses.fields(self):
            value = getattr(self, field.name)
            if not isinstance(value, field.type):
                value = field.type(value)
                setattr(self, field.name, value)


@dataclasses.dataclass
class GasChromatographSetting:
    """Gas chromatograph processing settings class

    Attributes
    ----------
    use_deconvolution : bool, optional
        If True, use deconvolution. Default is False.
    implemented_smooth_method : tuple, optional
        Smoothing methods that can be implemented. Default is ('savgol', 'hanning', 'blackman', 'bartlett', 'flat', 'boxcar').
    smooth_window : int, optional
        Window size for smoothing the ion chromatogram. Default is 5.
    smooth_method : str, optional
        Smoothing method to use. Default is 'savgol'. Other options are 'hanning', 'blackman', 'bartlett', 'flat', 'boxcar'.
    savgol_pol_order : int, optional
        Polynomial order for Savitzky-Golay smoothing. Default is 2.
    peak_derivative_threshold : float, optional
        Threshold for defining derivative crossing. Should be a value between 0 and 1.
        Defaults to 0.0005.
    peak_height_max_percent : float, optional
        Maximum height percentage used for baseline detection. Should be a value between 1 and 100.
        Defaults to 10.
    peak_max_prominence_percent : float, optional
        Maximum prominence percentage used for baseline detection. Should be a value between 1 and 100.
        Defaults to 1.
    min_peak_datapoints : float, optional
        Minimum number of data points used for peak detection. Should be a value between 0 and infinity.
        Defaults to 5.
    max_peak_width : float, optional
        Maximum peak width used for peak detection. Should be a value between 0 and infinity.
        Defaults to 0.1.
    noise_threshold_method : str, optional
        Method for detecting noise threshold. Default is 'manual_relative_abundance'.
    noise_threshold_methods_implemented : tuple, optional
        Methods for detected noise threshold that can be implemented. Default is ('auto_relative_abundance', 'manual_relative_abundance', 'second_derivative').
    std_noise_threshold : int, optional
        Default is 3.
    peak_height_min_percent : float, optional
        0-100 % used for peak detection. Default is 0.1.
    peak_min_prominence_percent : float, optional
        0-100 % used for peak detection. Default is 0.1.
    eic_signal_threshold : float, optional
        0-100 % used for extracted ion chromatogram peak detection. Default is 0.01.
    max_rt_distance : float, optional
        Maximum distance allowance for hierarchical cluster, in minutes. Default is 0.025.
    verbose_processing : bool, optional
        If True, print verbose processing information. Default is True.
    """

    use_deconvolution: bool = False

    implemented_smooth_method: tuple = (
        "savgol",
        "hanning",
        "blackman",
        "bartlett",
        "flat",
        "boxcar",
    )

    smooth_window: int = 5

    smooth_method: str = "savgol"

    savgol_pol_order: int = 2

    peak_derivative_threshold: float = 0.0005

    peak_height_max_percent: float = 10  # 1-100 % used for baseline detection use 0.1 for second_derivative and 10 for other methods

    peak_max_prominence_percent: float = 1  # 1-100 % used for baseline detection

    min_peak_datapoints: float = 5

    max_peak_width: float = 0.1

    noise_threshold_method: str = "manual_relative_abundance"

    noise_threshold_methods_implemented: tuple = (
        "auto_relative_abundance",
        "manual_relative_abundance",
        "second_derivative",
    )

    std_noise_threshold: int = 3

    peak_height_min_percent: float = 0.1  # 0-100 % used for peak detection

    peak_min_prominence_percent: float = 0.1  # 0-100 % used for peak detection

    eic_signal_threshold: float = (
        0.01  # 0-100 % used for extracted ion chromatogram peak detection
    )

    max_rt_distance: float = (
        0.025  # minutes, max distance allowance hierarchical clutter
    )

    verbose_processing: bool = True

    def __post_init__(self):
        # enforce datatype
        for field in dataclasses.fields(self):
            value = getattr(self, field.name)
            if not isinstance(value, field.type):
                value = field.type(value)
                setattr(self, field.name, value)


@dataclasses.dataclass
class CompoundSearchSettings:
    """Settings for compound search

    Attributes
    ----------
    url_database : str, optional
        URL for the database. Default is 'sqlite:///db/pnnl_lowres_gcms_compounds.sqlite'.
    ri_search_range : float, optional
        Retention index search range. Default is 35.
    rt_search_range : float, optional
        Retention time search range, in minutes. Default is 1.0.
    correlation_threshold : float, optional
        Threshold for correlation for spectral similarity. Default is 0.5.
    score_threshold : float, optional
        Threshold for compsite score. Default is 0.0.
    ri_spacing : float, optional
        Retention index spacing. Default is 200.
    ri_std : float, optional
        Retention index standard deviation. Default is 3.
    ri_calibration_compound_names : list, optional
        List of compound names to use for retention index calibration. Default is ['Methyl Caprylate', 'Methyl Caprate', 'Methyl Pelargonate', 'Methyl Laurate', 'Methyl Myristate', 'Methyl Palmitate', 'Methyl Stearate', 'Methyl Eicosanoate', 'Methyl Docosanoate', 'Methyl Linocerate', 'Methyl Hexacosanoate', 'Methyl Octacosanoate', 'Methyl Triacontanoate'].

    """

    url_database: str = "postgresql+psycopg://coremsappdb:coremsapppnnl@localhost:5432/lowres"  # 'postgresql+psycopg://postgres:labthomson0102@172.22.113.27:5432/GCMS' # 'sqlite:///db/pnnl_lowres_gcms_compounds.sqlite'

    ri_search_range: float = 35

    rt_search_range: float = 1.0  # used for retention index calibration

    correlation_threshold: float = 0.5  # used for calibration, spectral similarity

    score_threshold: float = 0.0

    ri_spacing: float = 200

    ri_std: float = 3  # in standard deviation

    ri_calibration_compound_names: List = dataclasses.field(default_factory=list)

    # calculates and export all spectral similarity methods
    exploratory_mode: bool = False

    score_methods: tuple = ("highest_sim_score", "highest_ss")

    output_score_method: str = "All"

    def __post_init__(self):
        # enforce datatype
        self.url_database = os.getenv(
            "SPECTRAL_GCMS_DATABASE_URL",
            "sqlite:///db/pnnl_lowres_gcms_compounds.sqlite",
        )

        for field in dataclasses.fields(self):
            value = getattr(self, field.name)
            if not isinstance(value, field.type):
                value = field.type(value)
                setattr(self, field.name, value)

        self.ri_calibration_compound_names = [
            "Methyl Caprylate",
            "Methyl Caprate",
            "Methyl Pelargonate",
            "Methyl Laurate",
            "Methyl Myristate",
            "Methyl Palmitate",
            "Methyl Stearate",
            "Methyl Eicosanoate",
            "Methyl Docosanoate",
            "Methyl Linocerate",
            "Methyl Hexacosanoate",
            "Methyl Octacosanoate",
            "Methyl Triacontanoate",
        ]


class MolecularLookupDictSettings:
    """Settings for molecular searching

    These are used to generate the database entries, do not change.

    Attributes
    ----------
    usedAtoms : dict, optional
        Dictionary of **element symbols** (most-abundant mono codes) to
        (min, max) count ranges. Keys must be element symbols present in
        ``Atoms.isotopes`` (e.g. ``C``, ``Fe``, ``Cl``), **not** specific
        isotope labels (e.g. ``13C``, ``54Fe``, ``37Cl``). Rare isotopes are
        produced by isotopologue expansion of mono formulas after assignment.
        Each key also needs a valence in ``used_atom_valences``.
        Default is {'C': (1, 90), 'H': (4, 200), 'O': (0, 12), 'N': (0, 0),
        'S': (0, 0), 'P': (0, 0), 'Cl': (0, 0)}.
    min_mz : float, optional
        Minimum m/z to use for searching. Default is 50.0.
    max_mz : float, optional
        Maximum m/z to use for searching. Default is 1200.0.
    min_dbe : float, optional
        Minimum double bond equivalent to use for searching. Default is 0.
    max_dbe : float, optional
        Maximum double bond equivalent to use for searching. Default is 50.
    use_pah_line_rule : bool, optional
        If True, use the PAH line rule. Default is False.
    isRadical : bool, optional
        If True, search for radical ions. Default is True.
    isProtonated : bool, optional
        If True, search for protonated ions. Default is True.
    url_database : str, optional
        URL for the database. Default is None.
    db_jobs : int, optional
        Number of jobs to use for database queries. Default is 1.
    used_atom_valences : dict, optional
        Dictionary of atoms and valences. Default is {'C': 4, '13C': 4, 'H': 1, 'O': 2, '18O': 2, 'N': 3, 'S': 2, '34S': 2, 'P': 3, 'Cl': 1, '37Cl': 1, 'Br': 1, 'Na': 1, 'F': 1, 'K': 0}.

    """

    ### DO NOT CHANGE IT! These are used to generate the database entries

    ### DO change when creating a new application database

    ### FOR search settings runtime and database query check use the MolecularFormulaSearchSettings class below

    ### C, H, N, O, S and P atoms are ALWAYS needed at usedAtoms
    ### if you don't want to include one of those atoms set the max and min at 0
    ### Keys must be element symbols (Atoms.isotopes), not rare-isotope labels
    ### you can include any mono element in Atoms.isotopes
    ### make sure to include the selected covalence at the used_atoms_valences when adding new atoms
    ### NOTE : Adducts atoms have zero covalence
    ### NOTE : Not using static variable because this class is distributed using multiprocessing
    def __init__(self):
        self.usedAtoms = {
            "C": (1, 90),
            "H": (4, 200),
            "O": (0, 12),
            "N": (0, 0),
            "S": (0, 0),
            "P": (0, 0),
            "Cl": (0, 0),
        }
        validate_used_atoms_keys(self.usedAtoms)

        self.min_mz = 50

        self.max_mz = 1200

        self.min_dbe = 0

        self.max_dbe = 50

        # overwrites the dbe limits above to DBE = (C + heteroatoms) * 0.9
        self.use_pah_line_rule = False

        self.isRadical = True

        self.isProtonated = True

        self.url_database = None

        self.db_jobs = 1

        self.used_atom_valences = {
            "C": 4,
            "13C": 4,
            "H": 1,
            "O": 2,
            "18O": 2,
            "N": 3,
            "S": 2,
            "34S": 2,
            "P": 3,
            "Cl": 1,
            "37Cl": 1,
            "Br": 1,
            "Na": 1,
            "F": 1,
            "K": 0,
        }


@dataclasses.dataclass
class MolecularFormulaSearchSettings:
    """Settings for molecular searching

    Attributes
    ----------
    use_isotopologue_filter : bool, optional
        If True, use isotopologue filter. Default is False.
    isotopologue_filter_threshold : float, optional
        Threshold for isotopologue filter. Default is 33.
    isotopologue_filter_atoms : tuple, optional
        Tuple of atoms to use for isotopologue filter. Default is ('Cl', 'Br').
    use_runtime_kendrick_filter : bool, optional
        If True, use runtime Kendrick filter. Default is False.
    use_min_peaks_filter : bool, optional
        If True, use minimum peaks filter. Default is True.
    min_peaks_per_class : int, optional
        Minimum number of peaks per class. Default is 15.
    url_database : str, optional
        URL for the database. Default is 'postgresql+psycopg://coremsappdb:coremsapppnnl@localhost:5432/coremsapp'.
    db_jobs : int, optional
        Number of jobs to use for database queries. Default is 1. Can increase to 3 when python environment supports it.
    db_chunk_size : int, optional
        Chunk size to use for database queries. Default is 300.
    ion_charge : int, optional
        **Legacy / unused for formula search.** Kept so older YAML/JSON/TOML
        and ``MolecularFormulaSearchSettings(ion_charge=...)`` keep loading
        without error. Default is -1. Search polarity comes from the mass
        spectrum or LCMS object (DI often -1 from data; LC has no default).
        Absolute multi-charge range uses ``min_ion_charge`` / ``max_ion_charge``
        only. Do not use this field for new workflows.
    min_ion_charge : int, optional
        Minimum **absolute** ion charge for molecular formula search. Default is 1.
        With ``max_ion_charge``, defines the inclusive absolute charge range searched
        at polarity-signed values (e.g. positive polarity and max 2 → z = +1, +2).
        No 13C-based charge determination is performed; every selected peak is
        searched at each charge and candidates are ranked by existing formula
        scores (isotopologue similarity, confidence). Peak ``polarity`` remains
        ±1 (legacy alias ``peak.ion_charge``); assignment charge lives on
        ``MolecularFormula.ion_charge``.
    max_ion_charge : int, optional
        Maximum **absolute** ion charge for molecular formula search. Default is 1
        (legacy single-charge behavior). Must be >= ``min_ion_charge``.
        Incompatible with ``isAdduct=True`` when greater than 1 (adduct search is
        single-charge only; multi-charge adducts are not modeled).
    min_hc_filter : float, optional
        Minimum hydrogen to carbon ratio. Default is 0.3.
    max_hc_filter : float, optional
        Maximum hydrogen to carbon ratio. Default is 3.
    min_oc_filter : float, optional
        Minimum oxygen to carbon ratio. Default is 0.0.
    max_oc_filter : float, optional
        Maximum oxygen to carbon ratio. Default is 1.2.
    min_op_filter : float, optional
        Minimum oxygen to phosphorous ratio. Default is 2.
    use_pah_line_rule : bool, optional
        If True, use the PAH line rule. Default is False.
    min_dbe : float, optional
        Minimum double bond equivalent to use for searching. Default is 0.
    max_dbe : float, optional
        Maximum double bond equivalent to use for searching. Default is 40.
    mz_error_score_weight : float, optional
        Weight ``w_err`` for the formula-level mass-error term
        (``MolecularFormula.average_mz_error_score``) in the composite
        ``confidence_score``. Default is 0.6. See the
        ``corems.molecular_formula`` package documentation.
    isotopologue_score_weight : float, optional
        Weight ``w_iso`` for the isotopologue similarity term
        (``MolecularFormula.isotopologue_similarity``) in the composite
        ``confidence_score``. Default is 0.4. Some literature examples use
        equal weights (0.5 / 0.5).
    adduct_atoms_neg : tuple, optional
        Tuple of atoms to use in negative polarity. Default is ('Cl', 'Br').
    adduct_atoms_pos : tuple, optional
        Tuple of atoms to use in positive polarity. Default is ('Na', 'K').
    score_methods : tuple, optional
        Tuple of score method that can be implemented.
        Default is ('S_P_lowest_error', 'N_S_P_lowest_error', 'lowest_error', 'prob_score', 'air_filter_error', 'water_filter_error', 'earth_filter_error').
    score_method : str, optional
        Score method to use. Default is 'prob_score'. Options are 'S_P_lowest_error', 'N_S_P_lowest_error', 'lowest_error', 'prob_score', 'air_filter_error', 'water_filter_error', 'earth_filter_error'.
    output_min_score : float, optional
        Minimum score for output. Default is 0.1.
    output_score_method : str, optional
        Score method to use for output. Default is 'All Candidates'.
    isRadical : bool, optional
        If True, search for radical ions. Default is False.
    isProtonated : bool, optional
        If True, search for protonated ions. Default is True.
    isAdduct : bool, optional
        If True, search for adduct ions. Default is False.
        Requires ``max_ion_charge == 1`` (and typically ``min_ion_charge == 1``);
        multi-charge formula search does not include adduct ion types.
    usedAtoms : dict, optional
        Dictionary of **element symbols** (most-abundant mono codes) to
        (min, max) count ranges for molecular formula search. Keys must be
        element symbols present in ``Atoms.isotopes`` (e.g. ``C``, ``Fe``,
        ``Cl``), **not** specific isotope labels (e.g. ``13C``, ``54Fe``,
        ``37Cl``). Rare / heavy isotopes are generated by isotopologue
        expansion of mono formulas after assignment (when
        ``find_isotopologues`` is enabled), not by listing them here.
        Invalid keys raise ``ValueError`` at settings construction, assignment,
        or search entry. Each key also needs a valence in
        ``used_atom_valences`` (usually from ``Atoms.atoms_covalence``).
        Default empty dict is filled with C and H ranges in
        ``__post_init__``.
    ion_types_excluded : list, optional
        List of ion types to exclude from molecular id search, commonly ['[M+CH3COO]-]'] or ['[M+COOH]-'] depending on mobile phase content. Default is [].
    ionization_type : str, optional
        Ionization type. Default is 'ESI'.
    min_ppm_error : float, optional
        Minimum ppm error. Default is -10.0.
    max_ppm_error : float, optional
        Maximum ppm error. Default is 10.0.
    min_abun_error : float, optional
        Minimum abundance error for isotolopologue search. Default is -100.0.
    max_abun_error : float, optional
        Maximum abundance error for isotolopologue search. Default is 100.0.
    mz_error_range : float, optional
        m/z error range. Default is 1.5.
    error_method : str, optional
        Error method. Default is 'None'. Options are 'distance', 'lowest', 'symmetrical','average' 'None'.
    mz_error_average : float, optional
        m/z error average. Default is 0.0.
    used_atom_valences : dict, optional
        Dictionary of atoms and valences. Default is {'C': 4, '13C': 4, 'H': 1, 'O': 2, '18O': 2, 'N': 3, 'S': 2, '34S': 2, 'P': 3, 'Cl': 1, '37Cl': 1, 'Br': 1, 'Na': 1, 'F': 1, 'K': 0}.
    verbose_processing: bool, optional
        If True, print verbose processing information. Default is True.
    """

    verbose_processing: bool = True

    use_isotopologue_filter: bool = False

    isotopologue_filter_threshold: float = 33

    isotopologue_filter_atoms: tuple = ("Cl", "Br")

    use_runtime_kendrick_filter: bool = False

    use_min_peaks_filter: bool = True

    min_peaks_per_class: int = 15

    url_database: str = (
        "postgresql+psycopg://coremsappdb:coremsapppnnl@localhost:5432/coremsapp"
    )

    db_jobs: int = 1

    db_chunk_size: int = 300

    # query setting========
    # Legacy BC only (parameter files / constructor). Not used for search.
    # Polarity: spectrum/LCMS data. Multi-z absolute range: min/max_ion_charge.
    ion_charge: int = -1

    # Absolute charge range for formula search (polarity supplies sign).
    # Defaults 1..1 preserve single-charge behavior.
    min_ion_charge: int = 1
    max_ion_charge: int = 1

    min_hc_filter: float = 0.3

    max_hc_filter: float = 3

    min_oc_filter: float = 0.0

    max_oc_filter: float = 1.2

    min_op_filter: float = 2

    use_pah_line_rule: bool = False

    min_dbe: float = 0

    max_dbe: float = 40

    mz_error_score_weight: float = 0.6

    isotopologue_score_weight: float = 0.4

    # look for close shell ions [M + Adduct]+ only considers metal set in the list adduct_atoms
    adduct_atoms_neg: tuple = ("Cl", "Br")

    adduct_atoms_pos: tuple = ("Na", "K")

    score_methods: tuple = (
        "S_P_lowest_error",
        "N_S_P_lowest_error",
        "lowest_error",
        "prob_score",
        "air_filter_error",
        "water_filter_error",
        "earth_filter_error",
    )

    score_method: str = "prob_score"

    output_min_score: float = 0.1

    output_score_method: str = "All Candidates"

    # depending on the polarity mode it looks for [M].+ , [M].-
    # query and automatically compile add entry if it doesn't exist

    isRadical: bool = False

    # depending on the polarity mode it looks for [M + H]+ , [M - H]+
    # query and automatically compile and push options if it doesn't exist
    isProtonated: bool = True

    isAdduct: bool = False

    usedAtoms: dict = dataclasses.field(default_factory=dict)
    ion_types_excluded: list = dataclasses.field(default_factory=list)

    # search setting ========

    ionization_type: str = "ESI"

    # empirically set / needs optimization
    min_ppm_error: float = -10.0  # ppm

    # empirically set / needs optimization
    max_ppm_error: float = 10.0  # ppm

    # empirically set / needs optimization set for isotopologue search
    min_abun_error: float = -100.0  # percentage

    # empirically set / needs optimization set for isotopologue search
    max_abun_error: float = 100.0  # percentage

    # empirically set / needs optimization
    mz_error_range: float = 1.5

    # 'distance', 'lowest', 'symmetrical','average' 'None'
    error_method: str = "None"

    mz_error_average: float = 0.0

    # used_atom_valences: {'C': 4, 'H':1, etc} = dataclasses.field(default_factory=dict)
    used_atom_valences: dict = dataclasses.field(default_factory=dict)

    def __setattr__(self, name, value):
        # Catch full reassignment of usedAtoms after construction (common API).
        # In-place mutation (usedAtoms[key] = ...) is validated at search entry.
        if name == "usedAtoms" and value is not None:
            validate_used_atoms_keys(value)
        super().__setattr__(name, value)

    def __post_init__(self):
        if not self.url_database or self.url_database == "":
            self.url_database = os.getenv(
                "COREMS_DATABASE_URL", "sqlite:///db/molformula.db"
            )
        # enforce datatype
        for field in dataclasses.fields(self):
            value = getattr(self, field.name)
            if not isinstance(value, field.type):
                value = field.type(value)
                setattr(self, field.name, value)

        # enforce C and H if either do not exists
        if "C" not in self.usedAtoms.keys():
            self.usedAtoms["C"] = (1, 100)
        if "H" not in self.usedAtoms.keys():
            self.usedAtoms["H"] = (1, 200)

        validate_used_atoms_keys(self.usedAtoms)

        # add cummon values
        current_used_atoms = self.used_atom_valences.keys()

        for atom in Atoms.atoms_covalence.keys():
            if atom not in current_used_atoms:
                covalence = Atoms.atoms_covalence.get(atom)

                if isinstance(covalence, int):
                    self.used_atom_valences[atom] = covalence

                else:
                    # will get the first number of all possible covalances, which should be the most commum
                    self.used_atom_valences[atom] = covalence[0]

        self.validate_ion_charge_settings()

    def validate_ion_charge_settings(self):
        """Validate absolute charge range and adduct compatibility.

        Raises
        ------
        ValueError
            If ``min_ion_charge`` / ``max_ion_charge`` are invalid, or if
            ``isAdduct`` is enabled with multi-charge search
            (``max_ion_charge > 1``).
        """
        min_z = int(self.min_ion_charge)
        max_z = int(self.max_ion_charge)
        if min_z < 1:
            raise ValueError("min_ion_charge must be >= 1")
        if max_z < min_z:
            raise ValueError("max_ion_charge must be >= min_ion_charge")
        # Multi-charge adducts ([M+Na+H]2+, [M+2Na]2+, etc.) are not modeled;
        # adduct search is single-charge only.
        if self.isAdduct and max_z > 1:
            raise ValueError(
                "isAdduct=True is incompatible with multi-charge formula search "
                f"(max_ion_charge={max_z}). Set max_ion_charge=1 for adduct "
                "search, or disable isAdduct for multi-charge protonated/radical "
                "search."
            )


@dataclasses.dataclass
class LCMSCollectionSettings:
    """Settings for LCMS collection class

    Attributes
    ----------
    cores : int, optional
        Number of cores to use for processing. Default is 1.
    drop_isotopologues : bool, optional
        If True, drop isotopologues from all analyses.
        Note that this will keep mass features identified as monoisotopes and any largest ion in deconvoluted mass spectrum.
        It will also keep mass features not identified as isotopologues or monoisotopes.
        Default is True.
    mass_feature_anchor_technique: list, optional
        List of mass feature anchor techniques for retention time alignment.
        Default is ['absolute_intensity'].
    mass_feature_anchor_techniques_available: tuple, optional
        Tuple of available mass feature anchor techniques for retention time alignment.
        Default is ('deconvoluted_mass_spectra', 'absolute_intensity', 'relative_intensity').
    mass_feature_anchor_absolute_intensity_threshold: int, optional
        Absolute intensity threshold for mass feature anchor for retention time alignment.
        Used when mass_feature_anchor_technique includes 'relative_intensity'.
        Default is 10000.
    mass_feature_anchor_relative_intensity_threshold: float, optional
        Relative intensity threshold (0-1) for mass feature anchor for retention time alignment.
        Removes the lower fraction of mass features by intensity from consideration.
        For example, 0.6 removes the lower 60% of intensity features.
        Used when mass_feature_anchor_technique includes 'relative_intensity'.
        Default is 0.6.
    alignment_minimum_matches: int, optional
        Minimum number of matched features required to attempt retention time alignment.
        If fewer matches are found between samples, alignment will be skipped for that sample.
        This is particularly useful when aligning blank samples or samples with very few features.
        Default is 5.
    alignment_hold_out_fraction: float, optional
        Hold out fraction for testing retention time alignment.
        Default is 0.3.
    alignment_acceptance_technique: list, optional
        List of alignment acceptance techniques for retention time alignment.
        Default is ['fraction_improved', 'mean_squared_error_improved'].
    alignment_acceptance_techniques_available: tuple, optional
        Tuple of available alignment acceptance techniques for retention time alignment.
        Default is ('fraction_improved', 'mean_squared_error_improved').
    alignment_acceptance_fraction_improved_threshold: float, optional
        Threshold for the improved fraction of the hold out mass features for accepting retention time alignment.
        Default is 0.5.
    alignment_mz_tol_ppm: int, optional
        m/z tolerance in ppm for retention time alignment and for consensus feature
        grouping isotope (and later adduct) mass deltas. Default is 5.
    alignment_rt_tol: float, optional
        Retention time tolerance in minutes for retention time alignment and for
        consensus feature grouping coelution windows. Default is 0.3.
    consensus_mz_tol_ppm: int, optional
        m/z tolerance in ppm for consensus mass feature alignment. Default is 5.
        The recommendation is that this value should be the same as alignment_mz_tol_ppm.
    consensus_rt_tol: float, optional
        Retention time tolerance for consensus mass feature alignment, in minutes. Default is 0.2.
    consensus_partition_size: int, optional
        Partition size for consensus mass feature alignment. Default is 5000.
    consensus_min_sample_fraction : float, optional
        Minimum fraction of samples (0-1) that must contain a cluster.
        Used for filtering consensus features and for gap-filling threshold.
        Default is 0.5 (50%). Higher values focus on more prevalent features.
    gap_fill_expand_on_miss : bool, optional
        If True, expands the search window when no peak is found inside the
        cluster bounds. m/z widens by consensus_mz_tol_ppm. Retention time
        widens by consensus_rt_tol minutes. Default is True.
    consensus_representative_metric : str, optional
        Metric used to determine the most representative sample for a consensus mass feature.
        Options:
        - 'intensity': Selects the mass feature with the highest intensity value
        - 'intensity_prefer_ms2': Selects the mass feature with the highest intensity among
          those that have MS2 scan numbers assigned. If no features have MS2 scans, falls
          back to selecting the highest intensity feature overall.
        Default is 'intensity_prefer_ms2'.
    consensus_representative_metrics_available : tuple, optional
        Tuple of available metrics for determining the most representative sample.
        Default is ('intensity', 'intensity_prefer_ms2').
    feature_group_isotope_atoms : tuple of str, optional
        Mono elements for natural-abundance isotope Δm edges via ``Atoms``
        (e.g. ``("C",)``). Default ``("C",)``. Not for tracer labeling.
    feature_group_min_isotope_abundance : float, optional
        Min natural abundance (0–1) for rare forms in isotope spacing.
        Default 0.01.
    feature_group_max_isotope_offset : int, optional
        Max M+n roll-up depth for one rare form (e.g. ¹³Cₙ). Default 4.
    feature_group_corr_threshold : float, optional
        Min Pearson correlation of apex ``intensity`` vectors for an edge
        (pairwise-complete; zeros dropped). Default 0.80.
    feature_group_min_shared_sample_fraction : float, optional
        Min fraction of samples with both heights > 0 before correlation
        is trusted (``ceil(fraction * n_samples)``). Default 0.15.
    feature_group_ion_types : tuple of str, optional
        Allow-list of ``ION_TYPE_DICT`` keys for adduct linking (``|z| = 1``).
        Empty/one type → isotopes only. Default is a curated common set
        (``DEFAULT_ION_TYPES``); narrow further to reduce false adduct links.
        Filtered by collection polarity at ``group_consensus_features()``.
    feature_group_constrain_annotation : bool, optional
        If True and labels exist, skip consensus isotopes in collection
        MS1/MS2/annotation and keep IDs only if ion type is in
        ``possible_ion_types``. Default True.
    feature_group_partition_size : int, optional
        Reserved RT-partition size for future multicore grouping.
        Default 5000.
    """

    # Settings for general processing
    cores: int = 1
    drop_isotopologues: bool = False

    # Settings for doing mass feature alignment
    _mass_feature_anchor_technique: list = dataclasses.field(
        default_factory=lambda: ["relative_intensity"]
    )
    mass_feature_anchor_techniques_available: tuple = (
        "deconvoluted_mass_spectra",
        "absolute_intensity",
        "relative_intensity",
    )
    mass_feature_anchor_absolute_intensity_threshold: int = 10000
    mass_feature_anchor_relative_intensity_threshold: float = 0.6
    alignment_minimum_matches: int = 5
    alignment_hold_out_fraction: float = 0.3
    _alignment_acceptance_technique: list = dataclasses.field(
        default_factory=lambda: ["fraction_improved", "mean_squared_error_improved"]
    )
    alignment_acceptance_techniques_available: tuple = (
        "fraction_improved",
        "mean_squared_error_improved",
    )
    alignment_acceptance_fraction_improved_threshold: float = 0.5
    alignment_mz_tol_ppm: int = 5
    alignment_rt_tol: float = 0.4

    # Consensus mass feature settings
    consensus_mz_tol_ppm: int = alignment_mz_tol_ppm
    consensus_rt_tol: float = 0.3
    consensus_partition_size: int = 10000
    filter_consensus_mass_features: bool = True
    consensus_min_sample_fraction: float = 0.5

    # Gap-filling settings
    gap_fill_expand_on_miss: bool = True

    # Consensus mass feature visualization parameters
    consensus_representative_metric: str = "intensity_prefer_ms2"
    consensus_representative_metrics_available: tuple = (
        "intensity",
        "intensity_prefer_ms2",
    )

    # Feature grouping (isotopes + z=1 adducts); RT/m/z use alignment_* tols
    feature_group_isotope_atoms: tuple = ("C",)
    feature_group_min_isotope_abundance: float = 0.01
    feature_group_max_isotope_offset: int = 4
    feature_group_corr_threshold: float = 0.80
    feature_group_min_shared_sample_fraction: float = 0.15
    feature_group_ion_types: tuple = dataclasses.field(
        default_factory=lambda: (
            __import__(
                "corems.mass_spectra.calc.feature_grouping",
                fromlist=["DEFAULT_ION_TYPES"],
            ).DEFAULT_ION_TYPES
        )
    )
    feature_group_constrain_annotation: bool = True
    feature_group_partition_size: int = 5000

    def __post_init__(self):
        self.consensus_mz_tol_ppm = self.alignment_mz_tol_ppm
        self._validate_alignment_acceptance_technique(
            self.alignment_acceptance_technique
        )
        self._validate_mass_feature_anchor_technique(self.mass_feature_anchor_technique)

    def _validate_alignment_acceptance_technique(self, techniques):
        for technique in techniques:
            if technique not in self.alignment_acceptance_techniques_available:
                raise ValueError(
                    f"Alignment acceptance technique '{technique}' is not available. Alignment acceptance technique must be passed as a list. Available techniques: {self.alignment_acceptance_techniques_available}"
                )

    def _validate_mass_feature_anchor_technique(self, techniques):
        for technique in techniques:
            if technique not in self.mass_feature_anchor_techniques_available:
                raise ValueError(
                    f"Mass feature anchor technique '{technique}' is not available. Alignment acceptance technique must be passed as a list. Available techniques: {self.mass_feature_anchor_techniques_available}"
                )

    @property
    def alignment_acceptance_technique(self):
        return self._alignment_acceptance_technique

    @alignment_acceptance_technique.setter
    def alignment_acceptance_technique(self, value):
        self._validate_alignment_acceptance_technique(value)
        self._alignment_acceptance_technique = value

    @property
    def mass_feature_anchor_technique(self):
        return self._mass_feature_anchor_technique

    @mass_feature_anchor_technique.setter
    def mass_feature_anchor_technique(self, value):
        self._validate_mass_feature_anchor_technique(value)
        self._mass_feature_anchor_technique = value
