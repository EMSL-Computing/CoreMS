import sys

sys.path.append(".")

import pytest

from corems.mass_spectrum.input.numpyArray import ms_from_array_centroid
from corems.molecular_id.search.molecularFormulaSearch import SearchMolecularFormulas


@pytest.mark.molecular_db
def test_run_molecular_formula_search(postgres_database):
    """Test for generating accurate molecular formula from mass and isotope using the local sql database"""
    # Generate a mass spectrum object from a list of mz and abundance
    mz = [760.58156938877, 761.58548]
    abundance = [1, 0.4]
    rp, s2n = [[1, 1], [1, 1]]
    mass_spectrum_obj = ms_from_array_centroid(
        mz, abundance, rp, s2n, "single mf search", polarity=1, auto_process=False
    )
    mass_spectrum_obj.settings.noise_threshold_method = "absolute_abundance"
    mass_spectrum_obj.settings.noise_threshold_absolute_abundance = 0

    # Set the settings for the molecular search on the mass spectrum object
    mass_spectrum_obj.molecular_search_settings.url_database = postgres_database
    mass_spectrum_obj.molecular_search_settings.error_method = "None"
    mass_spectrum_obj.molecular_search_settings.min_ppm_error = -5
    mass_spectrum_obj.molecular_search_settings.max_ppm_error = 5
    mass_spectrum_obj.molecular_search_settings.mz_error_range = 1
    mass_spectrum_obj.molecular_search_settings.isProtonated = True
    mass_spectrum_obj.molecular_search_settings.isRadical = False
    mass_spectrum_obj.molecular_search_settings.isAdduct = False
    mass_spectrum_obj.molecular_search_settings.usedAtoms = {
        "C": (1, 57),
        "H": (4, 200),
        "N": (0, 1),
    }

    # Process the mass spectrum object
    mass_spectrum_obj.process_mass_spec()

    # Run the molecular formula search on the mass spectrum object
    SearchMolecularFormulas(
        mass_spectrum_obj, find_isotopologues=True
    ).run_worker_ms_peaks([mass_spectrum_obj[0]])
    assert mass_spectrum_obj.to_dataframe().shape[0] > 1
    assert mass_spectrum_obj[0][0].string == "C56 H73 N1"
    assert mass_spectrum_obj[1][0].string == "C55 H73 N1 13C1"


@pytest.mark.molecular_db
def test_run_molecular_formula_search_adduct(postgres_database):
    """Test for generating accurate molecular formula from mass and isotope, for an adduct, using the local sql database"""
    # Generate a mass spectrum object from a list of mz and abundance
    mz = [782.563522, 783.566877]  # Na+ adduct of C56H73N1 and its M+1
    abundance = [1, 0.4]
    rp, s2n = [[1, 1], [1, 1]]
    mass_spectrum_obj = ms_from_array_centroid(
        mz, abundance, rp, s2n, "single mf search", polarity=1, auto_process=False
    )
    mass_spectrum_obj.settings.noise_threshold_method = "absolute_abundance"
    mass_spectrum_obj.settings.noise_threshold_absolute_abundance = 0

    # Set the settings for the molecular search on the mass spectrum object
    mass_spectrum_obj.molecular_search_settings.url_database = postgres_database
    mass_spectrum_obj.molecular_search_settings.error_method = "None"
    mass_spectrum_obj.molecular_search_settings.min_ppm_error = -5
    mass_spectrum_obj.molecular_search_settings.max_ppm_error = 5
    mass_spectrum_obj.molecular_search_settings.mz_error_range = 1
    mass_spectrum_obj.molecular_search_settings.isProtonated = True
    mass_spectrum_obj.molecular_search_settings.isRadical = False
    mass_spectrum_obj.molecular_search_settings.isAdduct = True
    mass_spectrum_obj.molecular_search_settings.usedAtoms = {
        "C": (1, 57),
        "H": (4, 200),
        "N": (0, 1),
    }
    mass_spectrum_obj.molecular_search_settings.use_min_peaks_filter = False
    mass_spectrum_obj.molecular_search_settings.use_isotopologue_filter = False

    # Process the mass spectrum object
    mass_spectrum_obj.process_mass_spec()

    # Run the molecular formula search on the mass spectrum object
    SearchMolecularFormulas(
        mass_spectrum_obj, find_isotopologues=True
    ).run_worker_ms_peaks([mass_spectrum_obj[0]])
    assert mass_spectrum_obj.to_dataframe().shape[0] > 1
    assert mass_spectrum_obj[0][0].string == "C56 H73 N1"
    assert mass_spectrum_obj[0][0].H_C == 73 / 56
    assert mass_spectrum_obj[1][0].string == "C55 H73 N1 13C1"
    assert mass_spectrum_obj[1][0].H_C == 73 / 56


@pytest.mark.molecular_db
def test_mspeak_search(mass_spectrum_ftms, postgres_database):
    mass_spectrum_ftms.molecular_search_settings.url_database = postgres_database
    mass_spectrum_ftms.molecular_search_settings.usedAtoms = {
        "C": (1, 100),
        "H": (4, 200),
        "O": (0, 10),
        "N": (0, 1),
        "P": (0, 1),
    }
    mass_spectrum_ftms.molecular_search_settings.isAdduct = False
    mass_spectrum_ftms.molecular_search_settings.isRadical = False
    mspeak_obj = mass_spectrum_ftms.most_abundant_mspeak
    assert round(mass_spectrum_ftms.most_abundant_mspeak.mz_exp, 2) == 421.04
    SearchMolecularFormulas(mass_spectrum_ftms).run_worker_ms_peaks([mspeak_obj])
    assert mspeak_obj.is_assigned
    # Try each of the possible filters
    mspeak_obj.molecular_formula_earth_filter()
    mspeak_obj.molecular_formula_water_filter()
    mspeak_obj.molecular_formula_air_filter()
    mspeak_obj.cia_score_S_P_error()
    mspeak_obj.cia_score_N_S_P_error()
    assert mspeak_obj.best_molecular_formula_candidate.string == "C29 H11 O2 P1"
    mspeak_obj[0].string_formated
    mspeak_obj[0].mz_error


@pytest.mark.molecular_db
def test_molecular_formula_search_db(mass_spectrum_ftms, postgres_database):
    mass_spectrum_ftms.molecular_search_settings.url_database = postgres_database
    mass_spectrum_ftms.molecular_search_settings.usedAtoms = {
        "C": (1, 100),
        "H": (4, 200),
        "O": (0, 10),
        "N": (0, 1),
        "P": (0, 1),
    }

    SearchMolecularFormulas(mass_spectrum_ftms, first_hit=True).run_worker_mass_spectrum()

    i = 0
    j = 0
    error = list()
    mass = list()
    abundance = list()

    for mspeak in mass_spectrum_ftms.sort_by_abundance():
        if mspeak.is_assigned:
            i += 1
            for mformula in mspeak:
                mass.append(mspeak.mz_exp)
                error.append(mformula.mz_error)
                abundance.append(mspeak.abundance)
        else:
            j += 1
            pass
    fraction_assigned = i / (i + j)
    assert fraction_assigned > 0.7


class _Candidate:
    """Minimal formula-DB row: what run_search/find_formulas use."""

    def __init__(self, formula):
        from corems.encapsulation.constant import Atoms

        self.formula = formula
        self.mass = sum(Atoms.atomic_masses[a] * n for a, n in formula.items())

    def to_dict(self):
        return dict(self.formula)

    def _protonated_mz(self, ion_charge):
        from corems.encapsulation.constant import Atoms

        return (
            self.mass
            + (ion_charge * Atoms.atomic_masses.get("H"))
            + (ion_charge * -1 * Atoms.electron_mass)
        ) / abs(ion_charge)


def _search_assignments(monkeypatch, prefilter, first_hit):
    """Run run_search on a small spectrum; return each peak's (formula, error) list."""
    from corems.encapsulation.constant import Labels
    from corems.molecular_id.search import molecularFormulaSearch as mfs

    if not prefilter:  # force the plain peak loop
        monkeypatch.setattr(
            mfs, "_STATEFUL_ERROR_METHODS", frozenset({"None", "distance"})
        )
    formulas = [  # N0 and N1: odd and even nominal ion masses
        {"C": c, "H": h + n, "O": o, "N": n} if n else {"C": c, "H": h, "O": o}
        for c in range(14, 26)
        for h in range(10, 34, 2)
        for o in range(4, 13)
        for n in (0, 1)
    ]
    query = {}
    for f in formulas:
        cand = _Candidate(f)
        query.setdefault(int(cand._protonated_mz(-1)), []).append(cand)
    # peaks: some exact candidates, some shifted 0.2 ppm, some far from any
    candidates = [c for lst in query.values() for c in lst]
    low_defect = [c for c in candidates if c._protonated_mz(-1) % 1 < 0.08]
    picks = candidates[::37] + low_defect[::5]  # low defect: neighbour nominal m/z
    mz = []
    for i, cand in enumerate(picks):
        shift = (0.0, 0.2e-6, 3e-6)[i % 3]
        mz.append(cand._protonated_mz(-1) * (1 + shift))
    mz = sorted(set(mz))
    abundance = [1000.0 + i for i in range(len(mz))]
    ms = ms_from_array_centroid(
        mz, abundance, [1e6] * len(mz), [100.0] * len(mz), "prefilter", polarity=-1,
        auto_process=False,
    )
    ms.settings.noise_threshold_method = "absolute_abundance"
    ms.settings.noise_threshold_absolute_abundance = 0
    ms.process_mass_spec()
    ms.molecular_search_settings.error_method = "None"
    # wide window: several candidates per peak, from both nominal masses
    ms.molecular_search_settings.min_ppm_error = -6000.0
    ms.molecular_search_settings.max_ppm_error = 6000.0
    search = SearchMolecularFormulas(
        ms, sql_db=object(), first_hit=first_hit, find_isotopologues=False
    )
    search.run_search(
        list(ms), query, ms.min_abundance, Labels.protonated_de_ion, -1
    )
    return [[(f.string, f.mz_error) for f in peak] for peak in ms]


@pytest.mark.parametrize("first_hit", [False, True])
def test_run_search_prefilter_matches_plain_loop(monkeypatch, first_hit):
    """The candidate prefilter in run_search assigns exactly what the plain loop does."""
    plain = _search_assignments(monkeypatch, prefilter=False, first_hit=first_hit)
    monkeypatch.undo()
    fast = _search_assignments(monkeypatch, prefilter=True, first_hit=first_hit)
    assert max(len(p) for p in plain) > 3
    assert fast == plain
