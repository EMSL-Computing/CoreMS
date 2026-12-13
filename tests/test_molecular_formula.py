__author__ = "Yuri E. Corilo"
__date__ = "Jul 22, 2019"

import numpy as np
import pytest

from corems.molecular_formula.calc import MolecularFormulaCalc as calc_module
from corems.molecular_formula.factory.MolecularFormulaFactory import (
    MolecularFormula,
    MolecularFormulaIsotopologue,
)
from corems.encapsulation.constant import Atoms, Labels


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
    bit: dict keys, key order, value types, ratios, order; or the same error."""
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
    assert described(mf._isotopologue_ratios(formula_dict, dynamic_range)) == expected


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
    for several peak abundances, also when called again on the same formula."""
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
        assert [(_described_dict(d), type(r), float(r).hex()) for d, r in got] == [
            (_described_dict(d), type(r), float(r).hex()) for d, r in kept
        ]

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
