__author__ = "Yuri E. Corilo"
__date__ = "Jun 24, 2019"


import re
import warnings

import IsoSpecPy
from numpy import absolute, array, exp, isnan, nextafter, power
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
        mass = 0
        for atom in dict_base.keys():
            mass = mass + Atoms.atomic_masses.get(atom) * dict_base.get(atom)

        kendrick_mass = (int(mass) / mass) * self.mz_calc

        nominal_km = int(kendrick_mass)

        kmd = (nominal_km - kendrick_mass) * 100

        # kmd = (nominal_km - km) * 1
        kmd = round(kmd, 0)

        return kmd, kendrick_mass, nominal_km

    def _cal_isotopologues(
        self, formula_dict, min_abundance, current_abundance, ms_dynamic_range
    ):
        """Calculate the isotopologues for a given molecular formula.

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

        # last update on 05-26-2020, Yuri E. Corilo

        # updated it to reflect min possible mass peak abundance
        cut_off_to_IsoSpeccPy = 1 - (1 / ms_dynamic_range)

        # print("cut_off_to_IsoSpeccPy", cut_off_to_IsoSpeccPy, current_abundance, min_abundance, ms_dynamic_range)
        # print(cut_off_to_IsoSpeccPy)
        atoms_labels = (
            atom
            for atom in formula_dict.keys()
            if atom != Labels.ion_type and atom != "H"
        )

        atoms_count = []
        masses_list_tuples = []
        props_list_tuples = []
        all_atoms_list = []

        for atom_label in atoms_labels:
            if Atoms.isotopes.get(atom_label)[1][0] is None:
                "This atom_label has no heavy isotope"
                atoms_count.append(formula_dict.get(atom_label))
                mass = Atoms.atomic_masses.get(atom_label)
                prop = Atoms.isotopic_abundance.get(atom_label)
                masses_list_tuples.append([mass])
                props_list_tuples.append([prop])
                all_atoms_list.append(atom_label)

            else:
                isotopes_label_list = Atoms.isotopes.get(atom_label)[1]

                if len(isotopes_label_list) > 1:
                    "This atom_label has two or more heavy isotope"
                    isotopos_labels = [i for i in isotopes_label_list]
                else:
                    "This atom_label only has one heavy isotope"
                    isotopos_labels = [isotopes_label_list[0]]

                # all_atoms_list.extend(isotopos_labels)
                isotopos_labels = [atom_label] + isotopos_labels

                all_atoms_list.extend(isotopos_labels)

                masses = [
                    Atoms.atomic_masses.get(atom_label)
                    for atom_label in isotopos_labels
                ]
                props = [
                    Atoms.isotopic_abundance.get(atom_label)
                    for atom_label in isotopos_labels
                ]

                atoms_count.append(formula_dict.get(atom_label))
                masses_list_tuples.append(masses)
                props_list_tuples.append(props)
        if legacy_isospec:
            iso = IsoSpecPy.IsoSpec(
                atoms_count,
                masses_list_tuples,
                props_list_tuples,
                cut_off_to_IsoSpeccPy,
            )
            conf = iso.getConfs()
            masses = conf[0]
            probs = exp(conf[1])
            molecular_formulas = conf[2]
            # print('conf', conf)
            # print('probs', conf[1])
        else:
            # This syntax in IsoSpecPy 2.2.2 yields the same information as the legacy approach
            iso = IsoSpecPy.IsoTotalProb(
                atomCounts=atoms_count,
                isotopeMasses=masses_list_tuples,
                isotopeProbabilities=props_list_tuples,
                prob_to_cover=cut_off_to_IsoSpeccPy,
                get_confs=True,
            )
            masses = list(iso.masses)
            probs = array(list(iso.probs))
            confs = list(iso.confs)

            molecular_formulas = []
            for x in confs:
                tmplist = []
                for y in x:
                    tmplist.extend(list(y))
                molecular_formulas.append(tmplist)

        new_formulas = []

        for isotopologue_index in range(len(iso)):
            # skip_mono_isotopic

            formula_list = molecular_formulas[isotopologue_index]
            new_formula_dict = dict(zip(all_atoms_list, formula_list))
            new_formula_dict[Labels.ion_type] = formula_dict.get(Labels.ion_type)
            if formula_dict.get("H"):
                new_formula_dict["H"] = formula_dict.get("H")

            new_formulas.append({x: y for x, y in new_formula_dict.items() if y != 0})

        # formula_dict in new_formulas check if monoisotopic is being returned
        if new_formulas:  # and formula_dict in new_formulas:
            # print(conf)
            # print(new_formulas)
            # print(atoms_count)
            # print(all_atoms_list)
            # print(masses_list_tuples)
            # print(props_list_tuples)
            # find where monoisotopic is
            index_mono = new_formulas.index(formula_dict)
            # calculate ratio iso/mono
            probs = list(probs / probs[index_mono])

            # delete the monoisotopic
            del probs[index_mono]
            del new_formulas[index_mono]

            # print('probs_exp', probs)
            for formulas, prob in zip(new_formulas, probs):
                theor_abundance = current_abundance * prob
                if theor_abundance > min_abundance:
                    # print(prob, theor_abundance, current_abundance)
                    yield (formulas, prob)
            # return zip(new_formulas, probs )

        # else:
        #    return []
