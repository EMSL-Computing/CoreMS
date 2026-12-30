__author__ = "Yuri E. Corilo"
__date__ = "Jun 24, 2019"


import re
import warnings
from numbers import Integral

import IsoSpecPy
from numpy import absolute, array, exp, inf, isnan, nextafter, power
from numpy import sum as np_sum

# this is to handle both versions of IsoSpecPy, 2.0.2 and 2.2.2
# TODO in a future release remove support for legacy isospecpy
from packaging import version

from corems.encapsulation.constant import (
    ADDUCT_ALIASES as _ADDUCT_ALIASES,
    Atoms,
    ION_TYPE_DICT,
    Labels,
)
from corems.encapsulation.factory.parameters import MSParameters

isospec_version = IsoSpecPy.__version__
if version.parse(isospec_version) > version.parse("2.0.2"):
    legacy_isospec = False
else:
    legacy_isospec = True
if legacy_isospec:
    from IsoSpecPy import IsoSpecPy

    warnings.warn(
        f"IsoSpecPy version {isospec_version} is installed, and support is deprecated. Please update to 2.2.2",
        DeprecationWarning,
    )


# element -> (isotope labels, masses, abundances) as IsoSpecPy gets them
_ELEMENT_ISOTOPES = {}
# element -> largest heavy-isotope abundance relative to the element's own label
_ELEMENT_MAX_HEAVY_RATIO = {}


def _element_isotopes(atom_label):
    """Isotope labels, masses and abundances of one element, for IsoSpecPy.

    The element's own label first, then its heavy isotopes in ``Atoms.isotopes``
    order (only the element's label if it has no heavy isotope). Read once per
    element from the ``Atoms`` tables.

    Parameters
    ----------
    atom_label : str
        Element symbol, e.g. "C".

    Returns
    -------
    tuple
        ``(labels, masses, abundances)``: a tuple of str and two lists of
        float (shared; do not modify).
    """
    entry = _ELEMENT_ISOTOPES.get(atom_label)
    if entry is None:
        heavy = Atoms.isotopes.get(atom_label)[1]
        labels = (atom_label,) if heavy[0] is None else (atom_label, *heavy)
        entry = _ELEMENT_ISOTOPES[atom_label] = (
            labels,
            [Atoms.atomic_masses.get(label) for label in labels],
            [Atoms.isotopic_abundance.get(label) for label in labels],
        )
    return entry


def _max_heavy_ratio(atom_label):
    """Largest ``p_heavy / p_own`` over the heavy isotopes of one element.

    Parameters
    ----------
    atom_label : str
        Element symbol, e.g. "C".

    Returns
    -------
    float
        0.0 if the element has no heavy isotope.
    """
    ratio = _ELEMENT_MAX_HEAVY_RATIO.get(atom_label)
    if ratio is None:
        own, *heavy = _element_isotopes(atom_label)[2]
        ratio = _ELEMENT_MAX_HEAVY_RATIO[atom_label] = max(
            (p / own for p in heavy), default=0.0
        )
    return ratio


class IsotopologuePattern:
    """Isotopologue distribution of the atoms of a formula other than H.

    What ``MolecularFormulaCalc._isotopologue_ratios`` computes before it
    builds a dict per configuration: the IsoSpecPy configurations other than
    the monoisotopic one, with their probability ratio to it. IsoSpecPy gets
    only the atoms other than H (and the ion type label), so the pattern
    depends only on those atoms and counts, in formula-dict order, and on
    the dynamic range: formulas that differ only in H or ion type share it.
    ``formula_dict`` and ``above`` add a formula's own H count and ion type.

    Parameters
    ----------
    labels : tuple of str
        Isotope labels, element by element (``_element_isotopes``).
    nested : bool
        True if a configuration holds one tuple of counts per element
        (IsoSpecPy >= 2.2), False if it is flat (legacy IsoSpecPy).
    mono : sequence or None
        The monoisotopic configuration; None if IsoSpecPy returned none.
    confs : list
        The other configurations.
    ratios : list of numpy.float64
        Probability of each configuration divided by the monoisotopic one.
    descending : bool, optional
        True if ``ratios`` is sorted highest first and holds only finite,
        non-negative values.
    """

    __slots__ = ("labels", "nested", "mono", "confs", "ratios", "descending")

    def __init__(self, labels, nested, mono, confs, ratios, descending=False):
        self.labels = labels
        self.nested = nested
        self.mono = mono
        self.confs = confs
        self.ratios = ratios
        self.descending = descending

    def formula_dict(self, conf, formula_dict):
        """The isotopologue dict of one configuration for ``formula_dict``.

        Built as ``_cal_isotopologues`` has always built it: isotope counts
        in label order, then the ion type label and H count of
        ``formula_dict``, zero counts dropped.
        """
        if self.nested:
            conf = [n for counts in conf for n in counts]
        new = {label: n for label, n in zip(self.labels, conf) if n != 0}
        ion_type = formula_dict.get(Labels.ion_type)
        if ion_type != 0:
            new[Labels.ion_type] = ion_type
        h = formula_dict.get("H")
        if h and h != 0:
            new["H"] = h
        return new

    def check(self, formula_dict):
        """Raise ValueError unless the monoisotopic dict equals ``formula_dict``.

        As ``new_formulas.index(formula_dict)`` did in ``_cal_isotopologues``
        (with unique labels, only the configuration with ``formula_dict``'s
        counts and no heavy isotope can equal it).
        """
        if self.mono is not None and self.formula_dict(self.mono, formula_dict) != (
            formula_dict
        ):
            raise ValueError(f"{formula_dict!r} is not in list")

    def sorted(self):
        """The pattern with configurations by ratio, highest first (stable)."""
        order = sorted(
            range(len(self.ratios)), key=self.ratios.__getitem__, reverse=True
        )
        ratios = [self.ratios[i] for i in order]
        return IsotopologuePattern(
            self.labels,
            self.nested,
            self.mono,
            [self.confs[i] for i in order],
            ratios,
            descending=all(0 <= r < inf for r in ratios),
        )

    def above(self, formula_dict, min_abundance, current_abundance):
        """Isotopologues whose expected abundance is above ``min_abundance``.

        Parameters
        ----------
        formula_dict : dict
            The formula whose H count and ion type label are added.
        min_abundance : float
            The minimum abundance.
        current_abundance : float
            The monoisotopic abundance; ``current_abundance * ratio`` is an
            isotopologue's expected abundance.

        Yields
        ------
        tuple
            ``(isotopologue formula dict, ratio)`` in pattern order; a new
            dict each time. With ``descending`` ratios and a non-negative
            abundance the expected abundances decrease, so the scan stops at
            the first one not above ``min_abundance``.
        """
        self.check(formula_dict)
        for conf, ratio in zip(self.confs, self.ratios):
            if current_abundance * ratio > min_abundance:
                yield self.formula_dict(conf, formula_dict), ratio
            elif self.descending and current_abundance >= 0:
                break


class MolecularFormulaCalc:
    """Class of calculations related to molecular formula

    This class is not intended to be used directly, but rather to be inherited by other classes in the molecular_formula/factory module like MolecularFormula and MolecularFormulaIsotopologue

    Attributes
    ----------
    mz_calc : float
        The m/z value of the molecular formula.
    neutral_mass : float
        The neutral mass of the molecular formula.
    ion_charge : int
        The ion charge of the molecular formula.
    _external_mz : float
        The externally provided m/z value of the molecular formula.
    _d_molecular_formula : dict
        The dictionary representation of the molecular formula.
    _mspeak_parent : object
        The parent MS peak object associated with the molecular formula.
    _assignment_mass_error : float
        The mass error of the molecular formula.

    Methods
    -------
    * _calc_resolving_power_low_pressure(B, T)
        Calculate the resolving power at low pressure.
    * _calc_resolving_power_high_pressure(B, T)
        Calculate the resolving power at high pressure.
    * _adduct_mz(adduct_atom, ion_charge)
        Get the m/z value of an adducted ion version of the molecular formula.
    * _protonated_mz(ion_charge)
        Get the m/z value of a protonated or deprotonated ion version of the molecular formula.
    * _radical_mz(ion_charge)
        Get the m/z value of a radical ion version of the molecular formula.
    * normalize_ion_type(ion_type)
        Map alternate LCMS adduct labels onto ``ion_type_dict`` keys.
    * charge_from_adduct(adduct)
        Parse integer charge from an LCMS adduct string.
    * get_ion_formula(neutral_formula, ion_type)
        Build ion formula string from neutral formula and LCMS adduct / ion type.
    * precursor_mz_from_formula(neutral_formula, ion_type, charge=None)
        Calculate precursor m/z from neutral formula and LCMS adduct / ion type.
    * _neutral_mass()
        Get the neutral mass of the molecular formula.
    * _calc_mz()
        Get the m/z value of the molecular formula.
    * _calc_assignment_mass_error(method='ppm')
        Calculate the mass error of the molecular formula.
    * _calc_mz_confidence(mean=0)
        Calculate the m/z confidence of the molecular formula.
    * _calc_isotopologue_confidence()
        Calculate the isotopologue confidence of the molecular formula.
    * normalize_distance(dist, dist_range)
        Normalize the distance value.
    * subtract_formula(formula_obj, formated=True)
        Subtract a formula from the current formula object.
    * _calc_average_mz_score()
        Calculate the average m/z error score of the molecular formula identification, including the isotopologues.

    Notes
    -----
    LCMS adduct helpers use :data:`~corems.encapsulation.constant.ION_TYPE_DICT`
    (``[M+H]+`` / ``[M-H]-``, etc.). Distinct from FTMS assignment labels in
    :class:`~corems.encapsulation.constant.Labels` (``DE_OR_PROTONATED``,
    ``RADICAL``, ``ADDUCT``) used by ``_calc_mz``.
    """

    # Back-compat aliases → corems.encapsulation.constant source of truth
    ion_type_dict = ION_TYPE_DICT
    ADDUCT_ALIASES = _ADDUCT_ALIASES

    def _calc_resolving_power_low_pressure(self, B, T):
        """
        Calculate the resolving power at low pressure.

        Parameters
        ----------
        B : float
            Magnetic Strength (Testa).
        T : float
            Transient time (seconds).

        """
        return (1.274 * 10000000 * B * T) * (1 / self.mz_calc)

    def _calc_resolving_power_high_pressure(self, B, T):
        """
        Calculate the resolving power at high pressure.

        Parameters
        ----------
        B : float
            Magnetic Strength (Testa).
        T : float
            Transient time (seconds).

        """
        return (2.758 * 10000000 * B * T) * (1 / self.mz_calc)

    def _adduct_mz(self, adduct_atom, ion_charge):
        """Get the m/z value of an adducted ion version of the molecular formula.

        Parameters
        ----------
        adduct_atom : str
            The adduct atom.
        ion_charge : int
            The ion charge.

        """
        return (
            self.neutral_mass
            + (Atoms.atomic_masses.get(adduct_atom))
            + (ion_charge * -1 * Atoms.electron_mass)
        ) / abs(ion_charge)

    def _protonated_mz(self, ion_charge):
        """Get the m/z value of a protonated or deprotonated ion version of the molecular formula.

        Parameters
        ----------
        ion_charge : int
            The ion charge.
        """
        return (
            self.neutral_mass
            + (ion_charge * Atoms.atomic_masses.get("H"))
            + (ion_charge * -1 * Atoms.electron_mass)
        ) / abs(ion_charge)

    def _radical_mz(self, ion_charge):
        """Get the m/z value of a radical ion version of the molecular formula.

        Parameters
        ----------
        ion_charge : int
            The ion charge.
        """
        return (self.neutral_mass + (ion_charge * -1 * Atoms.electron_mass)) / abs(
            ion_charge
        )

    @staticmethod
    def normalize_ion_type(ion_type: str) -> str:
        """Map alternate LCMS adduct labels onto ``ion_type_dict`` keys."""
        return MolecularFormulaCalc.ADDUCT_ALIASES.get(ion_type, ion_type)

    @staticmethod
    def charge_from_adduct(adduct: str) -> int:
        """Parse integer charge from an adduct string (e.g. ``[M+H]+``, ``[M+2H]2+``)."""
        a = (adduct or "").strip()
        m = re.search(r"(\d+)([+-])$", a)
        if m:
            return int(m.group(1)) * (1 if m.group(2) == "+" else -1)
        if a.endswith("+"):
            return 1
        if a.endswith("-"):
            return -1
        raise ValueError(f"cannot parse charge from adduct {adduct!r}")

    @staticmethod
    def get_ion_formula(neutral_formula, ion_type):
        """From a neutral formula and an ion type, return the formula of the ion.

        Parameters
        ----------
        neutral_formula : str
            Neutral formula as MolecularFormula-style (``'C2 H4 O2'``) or compact
            (``'C2H4O2'``; isotopes only handled in the spaced form).
        ion_type : str
            Ion type / adduct key (see ``ion_type_dict``), or a known alias.
            LCMS adduct notation (e.g. ``[M+H]+``), not FTMS ``Labels`` ion types.

        Returns
        -------
        str or None
            Ion formula string (e.g. ``'C2 H5 O2'``), or None if
            ``neutral_formula`` is not a string.
        """
        # Lazy import avoids circular dependency: factory inherits this class.
        from corems.molecular_formula.factory.MolecularFormulaFactory import (
            MolecularFormula,
        )

        if not isinstance(neutral_formula, str):
            return None

        ion_type = MolecularFormulaCalc.normalize_ion_type(ion_type)
        if ion_type not in MolecularFormulaCalc.ion_type_dict:
            raise KeyError(f"unsupported ion type {ion_type!r}")

        if re.search(r"\s", neutral_formula):
            formula_obj = MolecularFormula(neutral_formula, ion_charge=0)
        else:
            form_pre = re.sub(r"([A-Z])", r" \1", neutral_formula)[1:]
            elements = [re.findall(r"[A-Z][a-z]*", x) for x in form_pre.split()]
            counts = [re.findall(r"\d+", x) for x in form_pre.split()]
            formula_obj = MolecularFormula(
                dict(
                    zip(
                        [x[0] for x in elements],
                        [int(x[0]) if x else 1 for x in counts],
                    )
                ),
                ion_charge=0,
            )
        neutral_formula_dict = formula_obj.to_dict().copy()

        entry = MolecularFormulaCalc.ion_type_dict[ion_type]
        adduct_add_dict = entry["add"]
        for key in adduct_add_dict:
            if key in neutral_formula_dict:
                neutral_formula_dict[key] += adduct_add_dict[key]
            else:
                neutral_formula_dict[key] = adduct_add_dict[key]

        adduct_subtract = entry["sub"]
        for key in adduct_subtract:
            neutral_formula_dict[key] -= adduct_subtract[key]

        return MolecularFormula(neutral_formula_dict, ion_charge=0).string

    @staticmethod
    def polarity_from_ion_type(ion_type: str) -> str:
        """Return ``'positive'`` or ``'negative'`` from ``ION_TYPE_DICT``."""
        ion_type = MolecularFormulaCalc.normalize_ion_type(ion_type)
        if ion_type not in ION_TYPE_DICT:
            raise KeyError(f"unsupported ion type {ion_type!r}")
        return ION_TYPE_DICT[ion_type]["polarity"]

    @staticmethod
    def precursor_mz_from_formula(neutral_formula, ion_type, charge=None):
        """Calculated precursor m/z from neutral formula and adduct / ion type.

        Parameters
        ----------
        neutral_formula : str
            Neutral molecular formula.
        ion_type : str
            Adduct or ion type (``ion_type_dict`` key or alias).
            LCMS adduct notation (e.g. ``[M-H]-``), not FTMS ``Labels`` ion types.
        charge : int, optional
            Ion charge. If omitted, inferred from ``ion_type``.

        Returns
        -------
        float
            Precursor m/z of the ion.

        Raises
        ------
        KeyError
            If ``ion_type`` is not supported.
        ValueError
            If the ion formula cannot be built or charge cannot be inferred.
        """
        # Lazy import avoids circular dependency: factory inherits this class.
        from corems.molecular_formula.factory.MolecularFormulaFactory import (
            MolecularFormula,
        )

        ion_form = MolecularFormulaCalc.get_ion_formula(neutral_formula, ion_type)
        if ion_form is None:
            raise ValueError(
                f"could not build ion formula for {neutral_formula!r} {ion_type!r}"
            )
        if charge is None:
            charge = MolecularFormulaCalc.charge_from_adduct(
                MolecularFormulaCalc.normalize_ion_type(ion_type)
            )
        if charge == 0:
            raise ValueError("charge must be non-zero for precursor m/z")
        mf = MolecularFormula(ion_form, ion_charge=0)
        return float(
            (mf.neutral_mass + (charge * -1 * Atoms.electron_mass)) / abs(charge)
        )

    def _neutral_mass(self):
        """Get the neutral mass of the molecular formula."""

        mass = 0

        for each_atom in self._d_molecular_formula.keys():
            if each_atom != Labels.ion_type and each_atom != "HC":
                try:
                    mass = mass + Atoms.atomic_masses[
                        each_atom
                    ] * self._d_molecular_formula.get(each_atom)

                except:
                    print(Labels.ion_type, each_atom)

        return mass

    def _calc_mz(self):
        """Get the m/z value of the molecular formula, based on the ion charge and ion type."""

        if self.ion_charge is not None:
            if self._external_mz:
                return self._external_mz

            else:
                ion_type = self._d_molecular_formula.get(Labels.ion_type)

                if ion_type == Labels.protonated_de_ion:
                    return self.protonated_mz

                elif ion_type == Labels.radical_ion or ion_type == Labels.adduct_ion:
                    return self.radical_mz

                elif ion_type == Labels.neutral:
                    return self.neutral_mass

                elif self.ion_charge == 0:
                    return self.neutral_mass

                else:
                    # formula is probably ion form used for bruker ref list
                    return self.neutral_mass

        else:
            raise Exception("Please set ion charge first")

    def _calc_assignment_mass_error(self, method="ppm"):
        """Calculate the mass error of the molecular formula, based on the experimental m/z and the calculated m/z.

        Parameters
        ----------
        method : str, optional
            The method to calculate the mass error, by default 'ppm', but can be 'ppb'

        Raises
        ------
        Exception
            If the method is not 'ppm' or 'ppb'.
        Exception
            If there is no ms peak associated with the molecular formula instance.
        """

        if method == "ppm":
            multi_factor = 1000000

        elif method == "ppb":
            multi_factor = 1000000

        else:
            raise Exception(
                "method needs to be ppm or ppb, you have entered %s" % method
            )

        # mz_exp is read on every call: recalibration can change it after
        # the formula was assigned. mz_calc is cached on the formula.
        mz_exp = self._mspeak_parent.mz_exp
        if mz_exp:
            mz_calc = self.mz_calc
            self._assignment_mass_error = ((mz_exp - mz_calc) / mz_calc) * multi_factor

            return self._assignment_mass_error

        else:
            raise Exception(
                "No ms peak associated with the molecular formula instance %s", self
            )

    def _calc_mz_confidence(self, mean=0):
        """Calculate the monoisotopic peak Gaussian mass-accuracy score.

        Implementation for the public :attr:`mz_error_score` property.
        See that property and the ``corems.molecular_formula`` package
        documentation for the equation, ``predicted_std`` / 1.66 ppm
        fallback, and interpretation.

        Parameters
        ----------
        mean : float, optional
            Mean mass error (ppm) for the Gaussian; default 0 (calibrated
            spectrum with near-zero mean error).
        """

        # predicted_std not set: fallback width (ppm) for the Gaussian score
        if not self._mspeak_parent.predicted_std:
            self._mspeak_parent.predicted_std = 1.66

        return exp(
            -1
            * (
                power((self.mz_error - mean), 2)
                / (2 * power(self._mspeak_parent.predicted_std, 2))
            )
        )

    def _calc_isotopologue_confidence(self):
        """Calculate isotopologue abundance pattern similarity.

        Implementation for the public :attr:`isotopologue_similarity`
        property. See that property and the ``corems.molecular_formula``
        package documentation for interpretation.

        Returns
        -------
        float
            Similarity in about [0, 1], or 0.0 when no isotopologues are
            expected.
        """

        if self.is_isotopologue:
            # confidence of isotopologue is pure mz error
            # TODO add more features here

            mformula_index = self.mono_isotopic_formula_index
            mspeak_index = self.mspeak_index_mono_isotopic
            parent_ms = self._mspeak_parent._ms_parent
            if (
                mformula_index is None
                or mspeak_index is None
                or mspeak_index < 0
                or mspeak_index >= len(parent_ms)
            ):
                return 0.0
            mspeak = parent_ms[mspeak_index]
            if mformula_index < 0 or mformula_index >= len(mspeak):
                # Parent formula list was filtered (e.g. ion-type constrain);
                # stale isotopologue indexes should not fail export.
                return 0.0

            expected_isotopologues = mspeak[mformula_index].expected_isotopologues

            mono_mz = mspeak[mformula_index].mz_calc
            mono_abundance = mspeak.abundance

        else:
            mono_mz = self.mz_calc
            mono_abundance = self._mspeak_parent.abundance

            expected_isotopologues = self.expected_isotopologues
            # has isotopologues based on current dinamic range

        if expected_isotopologues:
            # Theoretical (reference) and observed (experimental) abundances
            # keyed by theoretical m/z. Plain dicts keep the last value for
            # a duplicate m/z key, as the former SpectralSimilarity path did.
            dict_mz_abund_ref = {mono_mz: mono_abundance}
            dict_mz_abund_exp = {mono_mz: mono_abundance}

            for mf in expected_isotopologues:
                dict_mz_abund_ref[mf.mz_calc] = mf.abundance_calc
                # molecular formula has been assigned to a peak
                if mf._mspeak_parent:
                    # stores mspeak abundance
                    dict_mz_abund_exp[mf.mz_calc] = mf._mspeak_parent.abundance
                else:
                    # unobserved isotopologue: smallest positive abundance
                    dict_mz_abund_exp[mf.mz_calc] = nextafter(0, 1)

            distance = self._isotopologue_manhattan_distance(
                dict_mz_abund_exp, dict_mz_abund_ref
            )
            correlation = 1 - self.normalize_distance(distance, [0, 2])
            # correlation = dwt_correlation(dict_mz_abund_exp, dict_mz_abund_ref)
            # correlation = cosine_correlation(dict_mz_abund_exp, dict_mz_abund_ref)

            if isnan(correlation):
                correlation = 0.00001

        else:
            # no isotopologue expected giving a correlation score of 0.0 but it needs optimization
            correlation = 0.0

        return correlation

    @staticmethod
    def _isotopologue_manhattan_distance(dict_mz_abund_exp, dict_mz_abund_ref):
        """Sum-normalized Manhattan distance between two m/z-keyed envelopes.

        Lightweight equivalent of
        ``SpectralSimilarity(exp, {"mz": ..., "abundance": ...}).manhattan_distance()``
        for the short isotopologue envelopes scored per candidate formula,
        without building a pandas DataFrame per call.

        Vectors are aligned on the union of m/z keys (experimental keys
        first, in insertion order), missing or NaN abundances are filled
        with 1e-10, each vector is divided by its own builtin ``sum`` and
        the absolute differences are summed with ``numpy.sum``. This
        follows the order of operations of the shared implementation so
        scores agree to floating-point rounding.

        Parameters
        ----------
        dict_mz_abund_exp : dict
            Observed abundance keyed by theoretical m/z.
        dict_mz_abund_ref : dict
            Theoretical abundance keyed by theoretical m/z.

        Returns
        -------
        float
            Distance in [0, 2] for non-degenerate envelopes; NaN or inf
            when a vector sums to zero (handled by the caller).
        """
        mz_keys = list(dict_mz_abund_exp)
        mz_keys.extend(mz for mz in dict_mz_abund_ref if mz not in dict_mz_abund_exp)

        exp_abun = array([dict_mz_abund_exp.get(mz) for mz in mz_keys], dtype=float)
        ref_abun = array([dict_mz_abund_ref.get(mz) for mz in mz_keys], dtype=float)
        exp_abun[isnan(exp_abun)] = 1e-10
        ref_abun[isnan(ref_abun)] = 1e-10

        exp_norm = exp_abun / sum(exp_abun)
        ref_norm = ref_abun / sum(ref_abun)

        return np_sum(absolute(exp_norm - ref_norm))

    def normalize_distance(self, dist, dist_range):
        """
        Normalize the distance value.

        Parameters
        ----------
        dist : float
            The distance value to be normalized.
        dist_range : list
            The range of the distance value.

        """
        result = (dist - dist_range[0]) / (dist_range[1] - dist_range[0])

        if result < 0:
            result = 0.0
        elif result > 1:
            result = 1.0

        return result

    def subtract_formula(self, formula_obj, formated=True):
        """Subtract a formula from the current formula object

        Parameters
        ----------
        formula_obj : MolecularFormula
            MolecularFormula object to be subtracted from the current formula object
        formated : bool, optional
            If True, returns the formula in string format, by default True

        """
        subtraction = {}
        for atom, value in self.to_dict().items():
            if atom != Labels.ion_type:
                if formula_obj.get(atom):
                    # value_subtraction = value - formula_obj.get(atom)
                    if value - formula_obj.get(atom) > 0:
                        subtraction[atom] = value - formula_obj.get(atom)
                else:
                    subtraction[atom] = value
        if formated:
            SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")
            SUP = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
        else:
            SUB = str.maketrans("0123456789", "0123456789")
            SUP = str.maketrans("0123456789", "0123456789")
        formula_srt = ""
        for atom in Atoms.atoms_order:
            if atom in subtraction.keys():
                formula_srt += atom.translate(SUP) + str(
                    int(subtraction.get(atom))
                ).translate(SUB)

        return formula_srt

    def _calc_average_mz_score(self):
        """Average mass-accuracy score over mono and expected isotopologues.

        Implementation for the public :attr:`average_mz_error_score`
        property. See that property and the ``corems.molecular_formula``
        package documentation for interpretation.
        """
        if self.is_isotopologue:
            # confidence of isotopologue is pure mz error
            # TODO add more features here

            mformula_index = self.mono_isotopic_formula_index
            mspeak_index = self.mspeak_index_mono_isotopic

            mspeak = self._mspeak_parent._ms_parent[mspeak_index]

            expected_isotopologues = mspeak[mformula_index].expected_isotopologues

        else:
            expected_isotopologues = self.expected_isotopologues
            # has isotopologues based on current dinamic range

        accumulated_mz_score = [self.mz_error_score]

        if expected_isotopologues:
            for mf in expected_isotopologues:
                # molecular formula has been assigned to a peak
                if mf._mspeak_parent:
                    # stores mspeak abundance
                    accumulated_mz_score.append(mf.mz_error_score)
                else:
                    # fill missing mz with abundance 0 and mz error score of 0
                    accumulated_mz_score.append(0.0)

        average_mz_score = sum(accumulated_mz_score) / len(accumulated_mz_score)

        if isnan(average_mz_score):
            average_mz_score = 0.0

        return average_mz_score

    def _calc_confidence_score(self):
        """Composite confidence score from mass error and isotopologues.

        Implementation for the public :attr:`confidence_score` property:

        ```
        CS = (w_err * average_mz_error_score) + (w_iso * isotopologue_similarity)
        ```

        with weights from the parent spectrum's molecular search settings.
        Assumes a calibrated spectrum with near-zero mean mass error.
        See the public property and the ``corems.molecular_formula`` package
        documentation for the full formulation and literature reference.
        """

        isotopologue_correlation = self.isotopologue_similarity
        average_mz_score = self.average_mz_error_score
        a = self._mspeak_parent._ms_parent.molecular_search_settings.mz_error_score_weight
        b = self._mspeak_parent._ms_parent.molecular_search_settings.isotopologue_score_weight

        score = (isotopologue_correlation * b) + (average_mz_score * a)

        return score

    def _calc_abundance_error(self, method="percentile"):
        """Calculate the abundance error of the molecular formula, based on the experimental abundance and the calculated abundance.

        Parameters
        ----------
        method : str, optional
            The method to calculate the abundance error, by default 'percentile', but can be 'ppm' or 'ppb'

        Returns
        -------
        float
            The abundance error of the molecular formula.

        Raises
        ------
        Exception
            If isotopologues were not calculated.
        """

        mult_factor = 100

        iso_abundance = self._mspeak_parent.abundance
        mono_abundance = self._mspeak_parent._ms_parent[
            self.mspeak_index_mono_isotopic
        ].abundance

        if self.prob_ratio:
            theor_abundance = mono_abundance * self.prob_ratio
            # self.parent need to have a MassSpecPeak associated with the MolecularFormula class
            return ((theor_abundance - iso_abundance) / theor_abundance) * mult_factor

        else:
            raise Exception("Please calc_isotopologues")

    def _calc_area_error(self, method="percentile"):
        """Calculate the area error of the molecular formula, based on the experimental area and the calculated area.

        Parameters
        ----------
        method : str, optional
            The method to calculate the area error, by default 'percentile', but can be 'ppm' or 'ppb'

        Returns
        -------
        float
            The area error of the molecular formula.

        Raises
        ------
        Exception
            If isotopologues were not calculated.
        """

        mult_factor = 100

        iso_area = self._mspeak_parent.area
        mono_area = self._mspeak_parent._ms_parent[self.mspeak_index_mono_isotopic].area

        if self.prob_ratio:
            if mono_area and iso_area:
                # exp_ratio = iso_area/mono_area

                area_calc = mono_area * self.prob_ratio

                # self.parent need to have a MassSpecPeak associated with the MolecularFormula class
                return ((area_calc - iso_area) / area_calc) * mult_factor
                # return ((self.prob_ratio - exp_ratio )/self.prob_ratio)*mult_factor

            else:
                # centroid mass spectrum
                return 0
        else:
            raise Exception("Please calc_isotopologues")

    def _calc_aromaticity_index_mod(self):
        """Calculate the modified aromaticity index of the molecular formula.

        Returns
        -------
        float
            The aromaticity index of the molecular formula.

        Notes
        -----
        Source Koch and Dittmar, 2006 https://doi.org/10.1002/rcm.2386
        corrected in https://doi.org/10.1002/rcm.7433
        """
        # Prepare empty dictionary to store the number of atoms of each element
        ai_es = {"C": 0, "H": 0, "O": 0, "N": 0, "S": 0}

        # Count the number of atoms of each element in the molecular formula, inclusive of isotopes
        for element in ai_es:
            elements_w_iso = [element] + Atoms.isotopes.get(element)[1]
            for element_w_iso in elements_w_iso:
                if element_w_iso in self._d_molecular_formula:
                    ai_es[element] += self._d_molecular_formula[element_w_iso]

        ai_n = (
            1
            + ai_es["C"]
            - (0.5 * ai_es["O"])
            - ai_es["S"]
            - (0.5 * (ai_es["N"] + ai_es["H"]))
        )
        ai_d = ai_es["C"] - (0.5 * ai_es["O"]) - ai_es["N"] - ai_es["S"]

        ai = ai_n / ai_d

        if ai < 0:
            ai = 0
        if ai > 1:
            ai = 1

        return ai

    def _calc_aromaticity_index(self):
        """Calculate the aromaticity index of the molecular formula.

        Returns
        -------
        float
            The aromaticity index of the molecular formula.

        Notes
        -----
        Source Koch and Dittmar, 2006 https://doi.org/10.1002/rcm.2386
        corrected in https://doi.org/10.1002/rcm.7433
        """
        # Prepare empty dictionary to store the number of atoms of each element
        ai_es = {"C": 0, "H": 0, "O": 0, "N": 0, "S": 0}

        # Count the number of atoms of each element in the molecular formula, inclusive of isotopes
        for element in ai_es:
            elements_w_iso = [element] + Atoms.isotopes.get(element)[1]
            for element_w_iso in elements_w_iso:
                if element_w_iso in self._d_molecular_formula:
                    ai_es[element] += self._d_molecular_formula[element_w_iso]

                ai_n = (
                    1
                    + ai_es["C"]
                    - (ai_es["O"])
                    - ai_es["S"]
                    - (0.5 * (ai_es["N"] + ai_es["H"]))
                )
        ai_d = ai_es["C"] - (ai_es["O"]) - ai_es["N"] - ai_es["S"]

        ai = ai_n / ai_d

        if ai < 0:
            ai = 0
        if ai > 1:
            ai = 1

        return ai

    def _calc_nosc(self):
        """Calculate the average nominal oxidation state of carbon

        Returns
        -------
        float
            The average nominal oxidation state of carbon

        Notes
        -----
        Source LaRowe and Van Cappellen, 2011 https://doi.org/10.1016/j.gca.2011.01.020
        """
        # Prepare empty dictionary to store the number of atoms of each element
        nosc_es = {"C": 0, "H": 0, "O": 0, "N": 0, "S": 0, "P": 0}

        # Count the number of atoms of each element in the molecular formula, inclusive of isotopes
        for element in nosc_es:
            elements_w_iso = [element] + Atoms.isotopes.get(element)[1]
            for element_w_iso in elements_w_iso:
                if element_w_iso in self._d_molecular_formula:
                    nosc_es[element] += self._d_molecular_formula[element_w_iso]

        nosc = (
            -(
                (
                    4 * nosc_es["C"]
                    + nosc_es["H"]
                    - 3 * nosc_es["N"]
                    - 2 * nosc_es["O"]
                    + 5 * nosc_es["P"]
                    - 2 * nosc_es["S"]
                )
                / nosc_es["C"]
            )
            + 4
        )

        # If nosc is infinite or negative infinity, set it to nan
        if nosc == float("inf") or nosc == float("-inf"):
            nosc = float("nan")

        return nosc

    @property
    def dbe_ai(self):
        """Calculate the double bond equivalent (DBE) of the molecular formula, based on the number of carbons, hydrogens, and oxygens."""

        carbons = self._d_molecular_formula.get("C")
        hydrogens = self._d_molecular_formula.get("H")
        oxygens = self._d_molecular_formula.get("O")
        return 1 + (((2 * carbons) - hydrogens - (2 * oxygens)) * 0.5)

    def _calc_dbe(self):
        """Calculate the double bond equivalent (DBE) of the molecular formula"""

        individual_dbe = 0

        for atom in self._d_molecular_formula.keys():
            if atom != Labels.ion_type:
                n_atom = int(self._d_molecular_formula.get(atom))

                clean_atom = "".join([i for i in atom if not i.isdigit()])

                if self._mspeak_parent:
                    valencia = self._mspeak_parent._ms_parent.molecular_search_settings.used_atom_valences.get(
                        clean_atom
                    )
                else:
                    valencia = MSParameters.molecular_search.used_atom_valences.get(
                        clean_atom
                    )
                # valencia = Atoms.atoms_covalence.get(atom)

                if type(valencia) is tuple:
                    valencia = valencia[0]
                if valencia > 0:
                    # print atom, valencia, n_atom, individual_dbe
                    individual_dbe = individual_dbe + (n_atom * (valencia - 2))
                else:
                    continue

        dbe = 1 + (0.5 * individual_dbe)

        if self.ion_type == Labels.adduct_ion:
            dbe = dbe + 0.5

        return dbe

    def _calc_kmd(self, dict_base):
        """Calculate the Kendrick mass defect (KMD) of the molecular formula, based on the monoisotopic mass and the Kendrick mass.

        Parameters
        ----------
        dict_base : dict
            The dictionary of the base formula, e.g. {'C':1, 'H':2}

        Returns
        -------
        tuple
            The tuple of the KMD, Kendrick mass, and nominal Kendrick mass.
        """
        return self._calc_kmd_from_factor(self._calc_kendrick_factor(dict_base))

    @staticmethod
    def _calc_kendrick_factor(dict_base):
        """Calculate the Kendrick scaling factor of a base formula.

        Parameters
        ----------
        dict_base : dict
            The dictionary of the base formula, e.g. {'C':1, 'H':2}

        Returns
        -------
        float
            ``int(mass) / mass``, where ``mass`` is the monoisotopic mass of
            the base formula.
        """
        mass = 0
        for atom in dict_base.keys():
            mass = mass + Atoms.atomic_masses.get(atom) * dict_base.get(atom)

        return int(mass) / mass

    def _calc_kmd_from_factor(self, kendrick_factor):
        """Calculate the KMD from a Kendrick scaling factor.

        Parameters
        ----------
        kendrick_factor : float
            The Kendrick scaling factor, from :meth:`_calc_kendrick_factor`.

        Returns
        -------
        tuple
            The tuple of the KMD, Kendrick mass, and nominal Kendrick mass.
        """
        kendrick_mass = kendrick_factor * self.mz_calc

        nominal_km = int(kendrick_mass)

        kmd = (nominal_km - kendrick_mass) * 100

        # kmd = (nominal_km - km) * 1
        kmd = round(kmd, 0)

        return kmd, kendrick_mass, nominal_km

    def _cal_isotopologues(
        self, formula_dict, min_abundance, current_abundance, ms_dynamic_range
    ):
        """Calculate the isotopologues for a given molecular formula.

        Yields the ``_isotopologue_ratios`` entries whose expected abundance
        (``current_abundance * ratio``) is above ``min_abundance``, in the
        same order.

        Parameters
        ----------
        formula_dict : dict
            The dictionary of the molecular formula. Example: {'C':10, 'H', 20, 'O', 2}
        min_abundance : float
            The minimum abundance.
        current_abundance : float
            The current monoisotopic abundance.
        ms_dynamic_range : float
            The dynamic range.


        Notes
        -----
        This is the primary function to look for isotopologues based on a monoisotopic molecular formula.
        It needs to be expanded to include the calculation of resolving power and plot the results.
        Use this function at runtime during the molecular identification algorithm only when a positive ID is observed to the monoisotopic ion.
        Use this function to simulate mass spectrum (needs resolving power calculation to be fully operational).
        It might break when adding non-conventional atoms (not yet tested).
        This function employs the IsoSpecPy library https://github.com/MatteoLacki/IsoSpec.


        """
        pattern = self._isotopologue_pattern(formula_dict, ms_dynamic_range)
        yield from pattern.above(formula_dict, min_abundance, current_abundance)

    def _can_have_isotopologue_above(
        self, formula_dict, min_abundance, current_abundance, ms_dynamic_range
    ):
        """Whether an isotopologue can be expected above ``min_abundance``.

        A bound that needs no isotope pattern. False means that the pattern
        would be computed without error and that none of its isotopologues
        would be kept, so it need not be computed.

        Parameters
        ----------
        formula_dict : dict
            The molecular formula (may include the ion type label).
        min_abundance : float
            The minimum abundance.
        current_abundance : float
            The monoisotopic abundance.
        ms_dynamic_range : float
            The dynamic range of the spectrum.

        Returns
        -------
        bool
            False only if ``isotopologues()`` would yield nothing and raise
            nothing; True if it may do either, or if an input is NaN.

        Notes
        -----
        The largest ratio of a singly substituted isotopologue to the
        monoisotopic one is::

            x = max(n * p_heavy / p_own)

        over the elements other than H (``n`` atoms each) and their heavy
        isotopes. In the multinomial distribution of an element, replacing
        one more atom by a heavy isotope already present ``k`` times, with
        ``m <= n`` atoms still unsubstituted, multiplies the ratio by
        ``m / (k + 1) * p_heavy / p_own <= x``. If ``x < 1``, no isotopologue
        therefore has a ratio above ``x``, which the best single substitution
        reaches: the bound is exact.

        ``x < 1`` also makes the monoisotopic configuration the most probable
        one. Any non-empty IsoSpecPy result then contains it (at a dynamic
        range of 1 the result is empty, which raises nothing), and the "is not
        in list" ValueError of ``_isotopologue_pattern`` cannot occur.
        Formulas that raise for another reason (no ion type label, a
        count that is not a positive integer, no atoms other than H) give True.

        The factor ``1 + 1e-9`` covers the rounding of IsoSpecPy's ratios
        (relative error about 1e-13).
        """
        if Labels.ion_type not in formula_dict:
            return True
        if not (ms_dynamic_range >= 1 and current_abundance >= 0):
            return True

        x = None
        for atom_label, count in formula_dict.items():
            if atom_label == Labels.ion_type:
                if count == 0:
                    return True
                continue
            if not isinstance(count, Integral) or count <= 0:
                return True
            if atom_label != "H":
                ratio = count * _max_heavy_ratio(atom_label)
                if x is None or ratio > x:
                    x = ratio
        if x is None:
            return True

        x *= 1 + 1e-9
        # negated, so that NaN gives True
        return not (x < 1 and current_abundance * x <= min_abundance)

    def _isotopologue_pattern(self, formula_dict, ms_dynamic_range):
        """IsoSpecPy configurations of a formula and their ratios to the monoisotopic one.

        IsoSpecPy covers ``1 - 1 / ms_dynamic_range`` of the isotope
        distribution of the atoms of ``formula_dict`` other than H (H is
        added back to every isotopologue); the monoisotopic configuration is
        removed and the others keep their IsoSpecPy order. The result depends
        only on those atoms and counts and on ``ms_dynamic_range``.

        Parameters
        ----------
        formula_dict : dict
            The molecular formula (may include the ion type label).
        ms_dynamic_range : float
            The dynamic range of the spectrum.

        Returns
        -------
        IsotopologuePattern
            Empty if IsoSpecPy returns no configuration.

        Raises
        ------
        ValueError
            If no configuration is the monoisotopic ``formula_dict``.
        """
        # last update on 05-26-2020, Yuri E. Corilo

        # updated it to reflect min possible mass peak abundance
        cut_off_to_IsoSpeccPy = 1 - (1 / ms_dynamic_range)

        labels = []
        atoms_count = []
        masses_list_tuples = []
        props_list_tuples = []
        mono = []  # counts of the monoisotopic configuration, per element
        for atom_label in formula_dict:
            if atom_label == Labels.ion_type or atom_label == "H":
                continue
            isotopes, masses, props = _element_isotopes(atom_label)
            count = formula_dict.get(atom_label)
            labels.extend(isotopes)
            atoms_count.append(count)
            masses_list_tuples.append(masses)
            props_list_tuples.append(props)
            mono.append((count,) + (0,) * (len(isotopes) - 1))
        labels = tuple(labels)

        if legacy_isospec:
            iso = IsoSpecPy.IsoSpec(
                atoms_count,
                masses_list_tuples,
                props_list_tuples,
                cut_off_to_IsoSpeccPy,
            )
            conf = iso.getConfs()
            probs = exp(conf[1])
            # flat configurations: one count per label
            nested = False
            confs = list(conf[2])[: len(iso)]
            mono = [n for counts in mono for n in counts]
            mono_index = next((i for i, c in enumerate(confs) if list(c) == mono), None)
        else:
            # This syntax in IsoSpecPy 2.2.2 yields the same information as the legacy approach
            iso = IsoSpecPy.IsoTotalProb(
                atomCounts=atoms_count,
                isotopeMasses=masses_list_tuples,
                isotopeProbabilities=props_list_tuples,
                prob_to_cover=cut_off_to_IsoSpeccPy,
                get_confs=True,
            )
            probs = array(list(iso.probs))
            # one tuple of counts per element
            nested = True
            confs = list(iso.confs)[: len(iso)]
            mono = tuple(mono)
            try:
                mono_index = confs.index(mono)
            except ValueError:
                mono_index = None

        if not confs:
            return IsotopologuePattern(labels, nested, None, [], [])

        pattern = IsotopologuePattern(labels, nested, None, confs, [])
        if len(set(labels)) != len(labels):
            # a label used twice (not in the Atoms tables): compare dicts
            dicts = [pattern.formula_dict(c, formula_dict) for c in confs]
            mono_index = dicts.index(formula_dict) if formula_dict in dicts else None
        if mono_index is None:
            raise ValueError(f"{formula_dict!r} is not in list")

        # calculate ratio iso/mono
        ratios = list(probs / probs[mono_index])
        # delete the monoisotopic
        del ratios[mono_index]
        pattern.mono = confs.pop(mono_index)
        pattern.ratios = ratios
        pattern.check(formula_dict)
        return pattern

    def _isotopologue_ratios(self, formula_dict, ms_dynamic_range):
        """Isotopologues of a formula with their abundance relative to it.

        The part of ``_cal_isotopologues`` that does not depend on the peak:
        the ``_isotopologue_pattern`` configurations as formula dicts.

        Parameters
        ----------
        formula_dict : dict
            The molecular formula (may include the ion type label).
        ms_dynamic_range : float
            The dynamic range of the spectrum.

        Returns
        -------
        list of tuple
            ``(isotopologue formula dict, probability ratio)`` in IsoSpecPy
            order; empty if IsoSpecPy returns no configuration.
        """
        pattern = self._isotopologue_pattern(formula_dict, ms_dynamic_range)
        return [
            (pattern.formula_dict(conf, formula_dict), ratio)
            for conf, ratio in zip(pattern.confs, pattern.ratios)
        ]
