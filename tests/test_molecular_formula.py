__author__ = "Yuri E. Corilo"
__date__ = "Jul 22, 2019"

import pickle
import sys
from types import SimpleNamespace

import numpy as np
import pytest

from corems.molecular_formula.calc import MolecularFormulaCalc as calc_module
from corems.molecular_formula.factory.MolecularFormulaFactory import (
    MolecularFormula,
    MolecularFormulaIsotopologue,
)
from corems.encapsulation.constant import Atoms, Labels
from corems.encapsulation.factory.processingSetting import MassSpecPeakSetting
from corems.ms_peak.factory.MSPeakClasses import ICRMassPeak


def test_molecular_formula_from_dict():
    """Test the parsing of a molecular formula string and the calculation of isotopologues"""
    formula_dict = {"C": 10, "H": 0, "O": 10, "Cl": 2, Labels.ion_type: "RADICAL"}
    ion_charge = 1
    formula_obj = MolecularFormula(
        molecular_formula=formula_dict, ion_charge=ion_charge
    )
    assert formula_obj.ion_type == "RADICAL"
    assert round(formula_obj.mz_calc, 2) == round(349.886303060457, 2)
    assert formula_obj.kmd == -50
    assert round(formula_obj.kendrick_mass, 2) == round(349.4956152007638, 2)
    assert formula_obj.knm == 349
    assert formula_obj.class_label == "O10 Cl2 -R"
    assert formula_obj.atoms_qnt("C") == 10
    assert formula_obj.atoms_symbol("13C") == "C"
    assert formula_obj.string == "C10 O10 Cl2"

    # Create isotopologues of the formula_obj
    isotopologues = list(formula_obj.isotopologues(0.01, 1, 500))
    assert round(isotopologues[0].mz_calc, 2) == round(351.883352980637, 2)
    assert round(isotopologues[0].prob_ratio, 2) == round(0.6399334750069298, 2)
    assert isotopologues[0].string == "C10 O10 Cl1 37Cl1"


def test_molecular_formula_from_string():
    """Test the parsing of a molecular formula string and the dealing with neutral mass"""
    ion_charge = 1
    formula_str = "C10 H21 N1"
    formula_obj = MolecularFormula(formula_str, ion_charge)
    assert formula_obj.string == "C10 H21 N1"
    assert formula_obj.ion_type is None
    # This returns a neutral mass since the ion type is not set and therefore the ion_type is interpreted as None - is that expected?
    assert round(formula_obj.mz_calc, 2) == round(formula_obj.neutral_mass, 2)


def test_molecular_formula_adducts():
    """Test the parsing of a molecular formula string with adducts and the calculation of isotopologues"""
    formula_obj = MolecularFormula(
        {"C": 6, "H": 10, "O": 6}, ion_charge=-1, ion_type="ADDUCT", adduct_atom="Cl"
    )

    isotopologues = list(formula_obj.isotopologues(0.05, 1, dynamic_range=1000))

    assert round(formula_obj.mz_calc, 2) == round(213.01713930162907, 2)
    assert round(isotopologues[0].mz_calc, 2) == round(215.01418922162907, 2)
    assert round(isotopologues[0].prob_ratio, 2) == round(0.3199577613516368, 2)
    assert isotopologues[0].string == "C6 H10 O6"
    assert isotopologues[0].adduct_atom == "37Cl"


def _isotopologue_ratios_4_2_0(formula_dict, ms_dynamic_range):
    """Frozen copy of MolecularFormulaCalc._cal_isotopologues as of CoreMS 4.2.0,
    without the abundance threshold: all (formula dict, ratio) in IsoSpecPy order."""
    cut_off_to_IsoSpeccPy = 1 - (1 / ms_dynamic_range)
    atoms_labels = (
        atom for atom in formula_dict.keys() if atom != Labels.ion_type and atom != "H"
    )
    atoms_count = []
    masses_list_tuples = []
    props_list_tuples = []
    all_atoms_list = []
    for atom_label in atoms_labels:
        if Atoms.isotopes.get(atom_label)[1][0] is None:
            atoms_count.append(formula_dict.get(atom_label))
            masses_list_tuples.append([Atoms.atomic_masses.get(atom_label)])
            props_list_tuples.append([Atoms.isotopic_abundance.get(atom_label)])
            all_atoms_list.append(atom_label)
        else:
            isotopes_label_list = Atoms.isotopes.get(atom_label)[1]
            if len(isotopes_label_list) > 1:
                isotopos_labels = [i for i in isotopes_label_list]
            else:
                isotopos_labels = [isotopes_label_list[0]]
            isotopos_labels = [atom_label] + isotopos_labels
            all_atoms_list.extend(isotopos_labels)
            masses = [Atoms.atomic_masses.get(a) for a in isotopos_labels]
            props = [Atoms.isotopic_abundance.get(a) for a in isotopos_labels]
            atoms_count.append(formula_dict.get(atom_label))
            masses_list_tuples.append(masses)
            props_list_tuples.append(props)
    if calc_module.legacy_isospec:
        iso = calc_module.IsoSpecPy.IsoSpec(
            atoms_count, masses_list_tuples, props_list_tuples, cut_off_to_IsoSpeccPy
        )
        conf = iso.getConfs()
        probs = np.exp(conf[1])
        molecular_formulas = conf[2]
    else:
        iso = calc_module.IsoSpecPy.IsoTotalProb(
            atomCounts=atoms_count,
            isotopeMasses=masses_list_tuples,
            isotopeProbabilities=props_list_tuples,
            prob_to_cover=cut_off_to_IsoSpeccPy,
            get_confs=True,
        )
        probs = np.array(list(iso.probs))
        molecular_formulas = []
        for x in list(iso.confs):
            tmplist = []
            for y in x:
                tmplist.extend(list(y))
            molecular_formulas.append(tmplist)
    new_formulas = []
    for isotopologue_index in range(len(iso)):
        formula_list = molecular_formulas[isotopologue_index]
        new_formula_dict = dict(zip(all_atoms_list, formula_list))
        new_formula_dict[Labels.ion_type] = formula_dict.get(Labels.ion_type)
        if formula_dict.get("H"):
            new_formula_dict["H"] = formula_dict.get("H")
        new_formulas.append({x: y for x, y in new_formula_dict.items() if y != 0})
    if new_formulas:
        index_mono = new_formulas.index(formula_dict)
        probs = list(probs / probs[index_mono])
        del probs[index_mono]
        del new_formulas[index_mono]
        return list(zip(new_formulas, probs))
    return []


@pytest.mark.parametrize("dynamic_range", [500, 20000])
@pytest.mark.parametrize(
    "formula, ion_type, adduct_atom",
    [
        ({"C": 20, "H": 30, "O": 5}, Labels.protonated_de_ion, None),
        ({"C": 15, "H": 20, "N": 1, "O": 2, "S": 1}, Labels.radical_ion, None),
        ({"C": 10, "H": 0, "O": 10, "Cl": 2}, Labels.radical_ion, None),
        ({"C": 6, "H": 10, "O": 6}, Labels.adduct_ion, "Cl"),
        # no ion type label: no configuration equals the formula dict
        ({"C": 8, "H": 12, "O": 2}, None, None),
    ],
)
def test_isotopologue_ratios_unchanged(formula, ion_type, adduct_atom, dynamic_range):
    """_isotopologue_ratios gives the frozen 4.2.0 function's output bit for
    bit (dict keys, key order, value types, ratios) in any order, or the same
    error. Order is not compared: see _unordered."""
    mf = MolecularFormula(formula, -1, ion_type=ion_type, adduct_atom=adduct_atom)

    def described(ratios):
        return [
            ([(k, type(v), v) for k, v in d.items()], type(r), float(r).hex())
            for d, r in ratios
        ]

    formula_dict = mf.to_dict()
    try:
        expected = described(_isotopologue_ratios_4_2_0(formula_dict, dynamic_range))
    except ValueError:
        # message not compared: list.index's wording changed in Python 3.14
        with pytest.raises(ValueError):
            mf._isotopologue_ratios(formula_dict, dynamic_range)
        return
    assert len(expected) > 3
    got = described(mf._isotopologue_ratios(formula_dict, dynamic_range))
    assert _unordered(got) == _unordered(expected)


def _unordered(items):
    """Items in a fixed order, so that two IsoSpecPy calls can be compared.

    IsoSpecPy < 2.6 picks the pivot that trims its last layer of
    configurations at random (std::mt19937 seeded from std::random_device),
    so the order of those configurations changes from one call to the next;
    the set does not. 2.6 made the pivots deterministic.
    """
    return sorted(items, key=repr)


def _described_dict(d):
    return [(k, type(v), v) for k, v in d.items()]


@pytest.mark.parametrize("dynamic_range", [1000, 20000])
@pytest.mark.parametrize(
    "formula, ion_type, adduct_atom",
    [
        ({"C": 20, "H": 30, "O": 5}, Labels.protonated_de_ion, None),
        ({"C": 25, "H": 30, "N": 1, "O": 8, "S": 1}, Labels.protonated_de_ion, None),
        ({"C": 10, "H": 0, "O": 10, "Cl": 2}, Labels.radical_ion, None),
        ({"C": 6, "H": 10, "O": 6}, Labels.adduct_ion, "Cl"),
    ],
)
def test_isotopologues_unchanged(formula, ion_type, adduct_atom, dynamic_range):
    """_cal_isotopologues and isotopologues() give the 4.2.0 output bit for bit
    for several peak abundances, also when called again on the same formula.
    _cal_isotopologues keeps IsoSpecPy's order, so only its contents are
    compared (see _unordered); isotopologues() sorts by ratio and is compared
    in order."""
    mf = MolecularFormula(formula, -1, ion_type=ion_type, adduct_atom=adduct_atom)
    formula_dict = mf.to_dict()
    ratios = _isotopologue_ratios_4_2_0(formula_dict, dynamic_range)
    # (min_abundance, mono abundance): keep almost all, then only a few
    for min_abundance, mono_abundance in [(1e-6, 1.0), (2e3, 1e5)] * 2:
        # 4.2.0 _cal_isotopologues: threshold in IsoSpecPy order
        # copies: MolecularFormulaIsotopologue changes its dict for adducts
        kept = [(dict(d), r) for d, r in ratios if mono_abundance * r > min_abundance]
        got = list(
            mf._cal_isotopologues(
                formula_dict, min_abundance, mono_abundance, dynamic_range
            )
        )
        assert _unordered(
            [(_described_dict(d), type(r), float(r).hex()) for d, r in got]
        ) == _unordered(
            [(_described_dict(d), type(r), float(r).hex()) for d, r in kept]
        )

        # 4.2.0 isotopologues(): stable sort by ratio, highest first
        expected = [
            MolecularFormulaIsotopologue(
                dict(iso[0]),
                iso[1],
                mono_abundance,
                mf.ion_charge,
                ion_type=mf.ion_type,
                adduct_atom=mf.adduct_atom,
            )
            for iso in sorted(kept, key=lambda iso: iso[1], reverse=True)
        ]
        got = list(mf.isotopologues(min_abundance, mono_abundance, dynamic_range))

        def described(isotopologues):
            return [
                (
                    _described_dict(iso.to_dict()),
                    iso.string,
                    iso.ion_type,
                    iso.adduct_atom,
                    float(iso.prob_ratio).hex(),
                    float(iso.abundance_calc).hex(),
                    float(iso.mz_calc).hex(),
                )
                for iso in isotopologues
            ]

        assert len(expected) >= 1
        assert described(got) == described(expected)


@pytest.mark.parametrize(
    "formula, ion_type, adduct_atom, element, heavy",
    [
        ({"C": 20, "H": 30, "O": 5}, Labels.protonated_de_ion, None, "C", "13C"),
        # the second heavy isotope of S, not C, gives the largest ratio
        (
            {"C": 3, "H": 7, "N": 1, "O": 2, "S": 1},
            Labels.protonated_de_ion,
            None,
            "S",
            "34S",
        ),
        ({"C": 6, "H": 10, "O": 6}, Labels.adduct_ion, "Cl", "Cl", "37Cl"),
    ],
)
def test_isotopologue_pattern_skipped_only_above_threshold(
    formula, ion_type, adduct_atom, element, heavy, monkeypatch
):
    """Around the abundance of the most abundant isotopologue, isotopologues()
    gives what the full pattern gives, and does not compute it above."""
    mf = MolecularFormula(formula, -1, ion_type=ion_type, adduct_atom=adduct_atom)
    abundance, dynamic_range = 1e5, 1000
    abundances = Atoms.isotopic_abundance
    count = mf.to_dict()[element]
    highest = abundance * count * abundances[heavy] / abundances[element]
    pattern = mf.sorted_isotopologue_pattern(mf.to_dict(), dynamic_range)

    def described(isotopologues):
        return [
            (iso.to_dict(), iso.adduct_atom, iso.prob_ratio, iso.abundance_calc)
            for iso in isotopologues
        ]

    below, at, above = highest * (1 - 1e-6), highest, highest * (1 + 1e-6)
    for min_abundance in (below, at, above):
        expected = described(
            mf.isotopologues_from_pattern(pattern, min_abundance, abundance)
        )
        got = described(mf.isotopologues(min_abundance, abundance, dynamic_range))
        assert got == expected
        if min_abundance == below:
            assert len(got) == 1

    def fail(*args):
        raise AssertionError("isotope pattern computed")

    monkeypatch.setattr(MolecularFormula, "_isotopologue_pattern", fail)
    assert list(mf.isotopologues(above, abundance, dynamic_range)) == []


@pytest.mark.parametrize(
    "formula, ion_type, dynamic_range",
    [
        # monoisotopic configuration not the most probable one, and not covered
        ({"C": 1, "Br": 4}, Labels.protonated_de_ion, 1.2),
        ({"C": 100, "H": 10}, Labels.protonated_de_ion, 1.2),
        # no ion type label: no configuration equals the formula dict
        ({"C": 8, "H": 12, "O": 2}, None, 1000),
    ],
)
def test_isotopologue_errors_kept_above_threshold(formula, ion_type, dynamic_range):
    """A formula whose pattern raises still raises when min_abundance is far
    above the peak abundance, instead of being skipped."""
    mf = MolecularFormula(formula, -1, ion_type=ion_type)
    with pytest.raises(ValueError):
        list(mf.isotopologues(1e9, 1.0, dynamic_range))


class _StubPeak(list):
    """Minimal peak: a list of formulas with the attributes the scores read."""

    def __init__(self, mz_exp, abundance, ms_parent):
        super().__init__()
        self.mz_exp = mz_exp
        self.abundance = abundance
        self._ms_parent = ms_parent


@pytest.mark.parametrize(
    "formula, ion_charge, ion_type, adduct_atom, expected_string",
    [
        ({"C": 10, "H": 12, "O": 5}, -1, Labels.protonated_de_ion, None, "C10 H12 O5"),
        (
            {"C": 15, "H": 20, "N": 1, "O": 6, "S": 1},
            1,
            Labels.radical_ion,
            None,
            "C15 H20 O6 N1 S1",
        ),
        ({"C": 6, "H": 10, "O": 6}, -1, Labels.adduct_ion, "Cl", "C6 H10 O6"),
        ({"C": 20, "H": 30, "O": 8}, 2, Labels.protonated_de_ion, None, "C20 H30 O8"),
        ({"C": 20, "H": 30, "O": 8}, -2, Labels.radical_ion, None, "C20 H30 O8"),
    ],
)
def test_cached_string_and_mz_match_fresh_computation(
    formula, ion_charge, ion_type, adduct_atom, expected_string
):
    """Cached string, mz_calc and mz_error are bit-identical to recomputation."""
    mf = MolecularFormula(
        formula, ion_charge, ion_type=ion_type, adduct_atom=adduct_atom
    )
    mz_exp = mf._calc_mz() * (1 + 0.4e-6)
    mf._mspeak_parent = SimpleNamespace(mz_exp=mz_exp)

    for _ in range(2):  # first access fills the cache, second reads it
        assert mf.string == expected_string
        assert mf.string == mf._calc_string()
        assert mf.mz_calc == mf._calc_mz()
        assert mf.mz_error == ((mz_exp - mf._calc_mz()) / mf._calc_mz()) * 1000000


def test_mz_calc_and_mz_error_follow_ion_type_and_mz_exp_changes():
    """ion_type changes refresh mz_calc; mz_exp changes refresh mz_error."""
    mf = MolecularFormula({"C": 10, "H": 12, "O": 5}, -1, ion_type=Labels.radical_ion)
    peak = SimpleNamespace(mz_exp=mf.mz_calc)
    mf._mspeak_parent = peak
    assert mf.mz_error == 0

    mf.ion_type = Labels.protonated_de_ion
    assert mf.mz_calc == mf._protonated_mz(-1)
    assert mf.mz_error == ((peak.mz_exp - mf.mz_calc) / mf.mz_calc) * 1000000
    assert mf.mz_error > 1000  # the peak is at the radical m/z, ~1 Da above [M-H]-

    # e.g. recalibration moves the peak after the formula was assigned
    peak.mz_exp = mf.mz_calc * (1 + 1e-6)
    assert mf.mz_error == pytest.approx(1.0)


def test_reading_mz_error_score_leaves_predicted_std_unset():
    """The 1.66 ppm fallback is used for the score but not stored (#320)."""
    mf = MolecularFormula(
        {"C": 10, "H": 10, "O": 6}, -1, ion_type=Labels.protonated_de_ion
    )
    # one fallback sigma away from the calculated m/z
    peak = SimpleNamespace(mz_exp=mf.mz_calc * (1 + 1.66e-6), predicted_std=None)
    mf._mspeak_parent = peak

    assert mf.mz_error_score == pytest.approx(np.exp(-0.5))
    assert peak.predicted_std is None


def test_zero_isotopologue_similarity_of_monoisotopic_formula_is_cached(
    monkeypatch,
):
    """A monoisotopic formula without expected isotopologues computes 0 once."""
    mf = MolecularFormula({"C": 10, "H": 12, "O": 5}, -1, ion_type=Labels.radical_ion)
    mf._mspeak_parent = SimpleNamespace(abundance=1000.0)
    calls = []
    original = MolecularFormula._calc_isotopologue_confidence

    def counting(self):
        calls.append(self)
        return original(self)

    monkeypatch.setattr(MolecularFormula, "_calc_isotopologue_confidence", counting)

    assert mf.isotopologue_similarity == 0.0
    assert mf.isotopologue_similarity == 0.0
    assert len(calls) == 1


def test_zero_isotopologue_similarity_of_isotopologue_formula_updates():
    """An isotopologue read before its monoisotopic formula is on the peak
    reports 0 and updates once the monoisotopic formula is there."""
    ms = []
    mono_peak = _StubPeak(300.0, 1000.0, ms)
    iso_peak = _StubPeak(301.0, 120.0, ms)
    ms.extend([mono_peak, iso_peak])

    mono = MolecularFormula(
        {"C": 15, "H": 20, "O": 6}, -1, ion_type=Labels.protonated_de_ion
    )
    mono._mspeak_parent = mono_peak
    iso = next(mono.isotopologues(1.0, mono_peak.abundance, 1000))
    mono.expected_isotopologues.append(iso)
    iso._mspeak_parent = iso_peak
    iso.mspeak_index_mono_isotopic = 0
    iso.mono_isotopic_formula_index = 0

    assert iso.isotopologue_similarity == 0.0  # mono formula not on its peak yet

    mono_peak.append(mono)
    assert iso.isotopologue_similarity > 0
    assert iso.isotopologue_similarity == mono.isotopologue_similarity


_KENDRICK_FORMULA = {"C": 16, "H": 20, "O": 7}
_DEFAULT_KENDRICK_BASE = {"C": 1, "H": 2}


def _kendrick_values(mf):
    return mf.kmd, mf.kendrick_mass, mf.knm


def _eager_kendrick_values(kendrick_base, ion_type=Labels.protonated_de_ion):
    """Values the eager constructor stored: _calc_kmd on a fresh formula."""
    mf = MolecularFormula(_KENDRICK_FORMULA, -1, ion_type=ion_type)
    return mf._calc_kmd(kendrick_base)


def _peak_with_kendrick_base(kendrick_base):
    """A peak whose spectrum uses ``kendrick_base``, holding one formula.

    A peak with no formulas is falsy, and the formula constructor then uses
    the default base, so one formula is attached first.
    """
    settings = MassSpecPeakSetting(kendrick_base=dict(kendrick_base))
    peak = ICRMassPeak(
        -1,
        331.1,
        1000,
        1e6,
        100,
        (1, 2, 3),
        0,
        ms_parent=SimpleNamespace(mspeaks_settings=settings),
    )
    peak.add_molecular_formula(
        MolecularFormula(_KENDRICK_FORMULA, -1, ion_type=Labels.protonated_de_ion)
    )
    return peak


def test_lazy_kendrick_values_match_eager_values():
    """Kendrick values use the base and ion type at construction (#323)."""
    peak_base = {"C": 1, "H": 2, "O": 1}
    peak = _peak_with_kendrick_base(peak_base)
    expected_peak = _eager_kendrick_values(peak_base)
    expected_default = _eager_kendrick_values(_DEFAULT_KENDRICK_BASE)
    assert expected_peak != expected_default

    with_parent = MolecularFormula(
        _KENDRICK_FORMULA, -1, ion_type=Labels.protonated_de_ion, mspeak_parent=peak
    )
    no_parent = MolecularFormula(
        _KENDRICK_FORMULA, -1, ion_type=Labels.protonated_de_ion
    )
    isotopologue = MolecularFormulaIsotopologue(
        {"C": 15, "13C": 1, "H": 20, "O": 7, Labels.ion_type: Labels.protonated_de_ion},
        0.17,
        1000,
        -1,
    )
    peak.add_molecular_formula(isotopologue)
    # changing the settings' base afterwards does not reach existing formulas
    peak._ms_parent.mspeaks_settings.kendrick_base["H"] = 4

    assert _kendrick_values(with_parent) == expected_peak
    assert _kendrick_values(no_parent) == expected_default
    assert _kendrick_values(isotopologue) == isotopologue._calc_kmd(
        _DEFAULT_KENDRICK_BASE
    )

    radical = MolecularFormula(_KENDRICK_FORMULA, -1, ion_type=Labels.radical_ion)
    radical.ion_type = Labels.protonated_de_ion
    assert _kendrick_values(radical) == _eager_kendrick_values(
        _DEFAULT_KENDRICK_BASE, ion_type=Labels.radical_ion
    )


def test_kendrick_base_survives_pickle_before_first_access():
    """A formula pickled before its first Kendrick access keeps its base."""
    peak_base = {"C": 1, "H": 2, "O": 1}
    mf = MolecularFormula(
        _KENDRICK_FORMULA,
        -1,
        ion_type=Labels.protonated_de_ion,
        mspeak_parent=_peak_with_kendrick_base(peak_base),
    )
    copy = pickle.loads(pickle.dumps(mf))
    assert _kendrick_values(copy) == _eager_kendrick_values(peak_base)
