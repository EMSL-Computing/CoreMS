__author__ = "Yuri E. Corilo"
__date__ = "Jul 29, 2019"


import math
from typing import Callable, List, NamedTuple, Optional, Tuple, Union

import numpy as np
import tqdm

from corems import chunks, timeit
from corems.encapsulation.constant import Labels
from corems.encapsulation.factory.processingSetting import validate_used_atoms_keys
from corems.molecular_formula.factory.MolecularFormulaFactory import MolecularFormula
from corems.molecular_id.factory.MolecularLookupTable import MolecularCombinations
from corems.molecular_id.factory.molecularSQL import MolForm_SQL
from corems.ms_peak.factory.MSPeakClasses import _MSPeak

last_error = 0
last_dif = 0
closest_error = 0
error_average = 0
nbValues = 0


# error_method values whose set_last_error moves the ppm window while candidates are
# accepted; with these the candidate prefilter in run_search is not used.
_STATEFUL_ERROR_METHODS = frozenset({"distance", "lowest", "symmetrical", "average"})


def _candidate_ion_mz(formula, ion_type, ion_charge, adduct_atom):
    """Ion m/z of a database candidate, exactly as find_formulas computes it."""
    if ion_type == Labels.protonated_de_ion:
        return formula._protonated_mz(ion_charge)
    elif ion_type == Labels.radical_ion:
        return formula._radical_mz(ion_charge)
    elif ion_type == Labels.adduct_ion and adduct_atom:
        return formula._adduct_mz(ion_charge=ion_charge, adduct_atom=adduct_atom)
    else:
        return formula.mz_calc


class FormulaSearchJob(NamedTuple):
    """One ion-type candidate batch for molecular formula search.

    Parameters
    ----------
    ion_charge : int
        Signed search charge for this batch.
    ion_type : str
        ``Labels`` ion type (protonated/deprotonated, radical, or adduct).
    adduct_atom : str or None
        Adduct element symbol when ``ion_type`` is adduct; otherwise None.
    candidate_formulas : dict
        Mapping of nominal m/z to formula objects, as consumed by ``run_search``.
    progress : str
        tqdm description for this class / ion type / charge.
    """

    ion_charge: int
    ion_type: str
    adduct_atom: Optional[str]
    candidate_formulas: dict
    progress: str


class SearchMolecularFormulas:
    """Class for searching molecular formulas in a mass spectrum.

    Parameters
    ----------
    mass_spectrum_obj : MassSpectrum
        The mass spectrum object.
    sql_db : MolForm_SQL, optional
        The SQL database object, by default None.
    first_hit : bool, optional
        Flag to indicate whether to skip peaks that already have a molecular formula assigned, by default False.
    find_isotopologues : bool, optional
        Flag to indicate whether to find isotopologues, by default True.

    Attributes
    ----------
    mass_spectrum_obj : MassSpectrum
        The mass spectrum object.
    sql_db : MolForm_SQL
        The SQL database object.
    first_hit : bool
        Flag to indicate whether to skip peaks that already have a molecular formula assigned.
    find_isotopologues : bool
        Flag to indicate whether to find isotopologues.


    Methods
    -------
    * run_search().
        Run the molecular formula search.
    * run_worker_mass_spectrum().
        Run the molecular formula search on the mass spectrum object.
    * run_worker_ms_peaks().
        Run the molecular formula search on the given list of mass spectrum peaks.
    * database_to_dict().
        Convert the database results to a dictionary.
    * run_molecular_formula().
        Run the molecular formula search on the given list of mass spectrum peaks.
    * search_mol_formulas().
        Search for molecular formulas in the mass spectrum.
    * ion_charges_for_search().
        Build the signed charge tuple from polarity and absolute min/max settings.

    """

    def __init__(
        self,
        mass_spectrum_obj,
        sql_db=None,
        first_hit: bool = False,
        find_isotopologues: bool = True,
    ):
        self.first_hit = first_hit

        self.find_isotopologues = find_isotopologues

        self.mass_spectrum_obj = mass_spectrum_obj

        # Catch in-place usedAtoms mutations after settings construction
        validate_used_atoms_keys(mass_spectrum_obj.molecular_search_settings.usedAtoms)

        if not sql_db:
            self.sql_db = MolForm_SQL(
                url=mass_spectrum_obj.molecular_search_settings.url_database
            )

        else:
            self.sql_db = sql_db

    def __enter__(self):
        """Open the SQL database connection."""
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        """Close the SQL database connection."""
        self.sql_db.close()

        return False

    @staticmethod
    def ion_charges_for_search(
        polarity: Union[int, str],
        min_ion_charge: int = 1,
        max_ion_charge: int = 1,
    ) -> Tuple[int, ...]:
        """Signed ion charges to use for molecular formula search.

        Absolute charges from ``min_ion_charge`` through ``max_ion_charge``
        (inclusive) are multiplied by the polarity sign. No charge-state
        determination is performed; every selected peak is searched at each
        returned charge and candidates are ranked by formula scores.

        Parameters
        ----------
        polarity : int or str
            Mass-spectrum polarity as ``+1`` / ``-1``, or LCMS polarity string
            ``"positive"`` / ``"negative"``.
        min_ion_charge : int, optional
            Minimum absolute charge (default 1).
        max_ion_charge : int, optional
            Maximum absolute charge (default 1). Must be >= ``min_ion_charge``.

        Returns
        -------
        tuple of int
            Signed charges sorted by ``(abs(z), z)`` so lower |z| is first
            (relevant when ``first_hit=True``).

        Raises
        ------
        ValueError
            If polarity is invalid, min < 1, or max < min.
        """
        min_z = int(min_ion_charge)
        max_z = int(max_ion_charge)
        if min_z < 1:
            raise ValueError("min_ion_charge must be >= 1")
        if max_z < min_z:
            raise ValueError("max_ion_charge must be >= min_ion_charge")

        if isinstance(polarity, str):
            p = polarity.strip().lower()
            if p == "positive":
                sign = 1
            elif p == "negative":
                sign = -1
            else:
                raise ValueError(
                    "polarity string must be 'positive' or 'negative', "
                    f"got {polarity!r}"
                )
        else:
            pol = int(polarity)
            if pol == 0:
                raise ValueError("polarity must be non-zero")
            sign = 1 if pol > 0 else -1

        charges = [sign * z for z in range(min_z, max_z + 1)]
        return tuple(sorted(charges, key=lambda z: (abs(z), z)))

    @staticmethod
    def _iter_ion_type_jobs(settings, dict_res, classe_str, ion_charge):
        """Yield ion-type candidate jobs for one heteroatom class at one charge.

        Encodes shared search policy: protonated and radical follow the
        corresponding settings flags; adduct search runs only when adducts
        are enabled and ``abs(ion_charge) == 1``. Empty candidate lists and
        missing ``dict_res`` keys are skipped.

        Parameters
        ----------
        settings : MolecularFormulaSearchSettings
            Molecular formula search settings (ion-type flags).
        dict_res : dict
            Result of ``database_to_dict`` for this charge: protonated/radical
            map class string to a nominal-m/z query dict; adduct maps adduct
            atom to that class mapping.
        classe_str : str
            Heteroatom class key as stored in ``dict_res``.
        ion_charge : int
            Signed ion charge for this batch.

        Yields
        ------
        FormulaSearchJob
            One job per enabled ion type (and per adduct atom) with candidates.
        """
        if settings.isProtonated:
            by_class = (dict_res.get(Labels.protonated_de_ion) or {}).get(classe_str)
            if by_class:
                yield FormulaSearchJob(
                    ion_charge=ion_charge,
                    ion_type=Labels.protonated_de_ion,
                    adduct_atom=None,
                    candidate_formulas=by_class,
                    progress=(
                        "Started molecular formula search for class %s, "
                        "(de)protonated z=%s " % (classe_str, ion_charge)
                    ),
                )

        if settings.isRadical:
            by_class = (dict_res.get(Labels.radical_ion) or {}).get(classe_str)
            if by_class:
                yield FormulaSearchJob(
                    ion_charge=ion_charge,
                    ion_type=Labels.radical_ion,
                    adduct_atom=None,
                    candidate_formulas=by_class,
                    progress=(
                        "Started molecular formula search for class %s, "
                        "radical z=%s " % (classe_str, ion_charge)
                    ),
                )

        # Adduct search only at |z|==1; multi-charge adducts are not modeled.
        if settings.isAdduct and abs(ion_charge) == 1:
            dict_atoms_formulas = dict_res.get(Labels.adduct_ion) or {}
            for adduct_atom, dict_by_class in dict_atoms_formulas.items():
                by_class = dict_by_class.get(classe_str)
                if by_class:
                    yield FormulaSearchJob(
                        ion_charge=ion_charge,
                        ion_type=Labels.adduct_ion,
                        adduct_atom=adduct_atom,
                        candidate_formulas=by_class,
                        progress=(
                            "Started molecular formula search for class %s, "
                            "adduct z=%s " % (classe_str, ion_charge)
                        ),
                    )

    @staticmethod
    def _run_formula_search_jobs(
        classes,
        nominal_mzs,
        mf_search_settings,
        search_charges,
        sql_db,
        apply_fn: Callable[[FormulaSearchJob], None],
    ):
        """Run charge × class × ion-type search, applying each candidate batch.

        Loads the formula database once per charge per class chunk. Does not
        close ``sql_db``. tqdm iterates class chunks; the description is the
        job ``progress`` string.

        Parameters
        ----------
        classes : list
            Heteroatom class tuples from ``MolecularCombinations.runworker``.
        nominal_mzs : list
            Nominal m/z values to load from the database.
        mf_search_settings : MolecularFormulaSearchSettings
            Search settings (chunk size, ion-type flags, verbosity).
        search_charges : sequence of int
            Signed charges from ``ion_charges_for_search``.
        sql_db : MolForm_SQL
            Open formula database connection.
        apply_fn : callable
            Called with each ``FormulaSearchJob``. Path-specific: DI uses
            ``run_search``; LC uses ``search_spectra_against_candidates``.
        """
        verbose = mf_search_settings.verbose_processing
        for classe_chunk in chunks(classes, mf_search_settings.db_chunk_size):
            classes_str_list = [class_tuple[0] for class_tuple in classe_chunk]
            for ion_charge in search_charges:
                dict_res = SearchMolecularFormulas.database_to_dict(
                    classes_str_list,
                    nominal_mzs,
                    mf_search_settings,
                    ion_charge,
                    sql_db=sql_db,
                )
                pbar = tqdm.tqdm(classe_chunk, disable=not verbose)
                for classe_tuple in pbar:
                    classe_str = classe_tuple[0]
                    for job in SearchMolecularFormulas._iter_ion_type_jobs(
                        mf_search_settings, dict_res, classe_str, ion_charge
                    ):
                        pbar.set_description_str(desc=job.progress, refresh=True)
                        apply_fn(job)

    def run_search(
        self,
        mspeaks: list,
        query: dict,
        min_abundance: float,
        ion_type: str,
        ion_charge: int,
        adduct_atom=None,
    ):
        """Run the molecular formula search.

        Parameters
        ----------
        mspeaks : list of MSPeak
            The list of mass spectrum peaks.
        query : dict
            The query dictionary containing the possible molecular formulas.
        min_abundance : float
            The minimum abundance threshold.
        ion_type : str
            The ion type.
        ion_charge : int
            The ion charge.
        adduct_atom : str, optional
            The adduct atom, by default None.
        """

        def get_formulas(nominal_overlay: float = 0.1):
            """
            Get the list of formulas based on the nominal overlay.

            Parameters
            ----------
            nominal_overlay : float, optional
                The nominal overlay, by default 0.1.

            Returns
            -------
            list
                The list of formulas.
            """
            nominal_mz = ms_peak.nominal_mz_exp

            defect_mass = ms_peak.mz_exp - nominal_mz
            nominal_masses = [nominal_mz]

            if (defect_mass) >= 1 - nominal_overlay:
                nominal_masses.append(nominal_mz + 1)
            elif (defect_mass) <= nominal_overlay:
                nominal_masses.append(nominal_mz - 1)

            list_formulas_candidates = []

            for nominal_mass in nominal_masses:
                if nominal_mass in query.keys():
                    list_formulas_candidates.extend(query.get(nominal_mass))

            return list_formulas_candidates

        all_assigned_indexes = list()

        # molecular_search_settings = self.mass_spectrum_obj.molecular_search_settings

        search_molfrom = SearchMolecularFormulaWorker(
            find_isotopologues=self.find_isotopologues
        )

        settings = self.mass_spectrum_obj.molecular_search_settings
        if settings.error_method not in _STATEFUL_ERROR_METHODS:
            self._run_search_prefiltered(
                mspeaks,
                query,
                min_abundance,
                ion_type,
                ion_charge,
                adduct_atom,
                search_molfrom,
            )
            return

        for ms_peak in mspeaks:
            # already assigned a molecular formula
            if self.first_hit:
                if ms_peak.is_assigned:
                    continue

            ms_peak_indexes = search_molfrom.find_formulas(
                get_formulas(),
                min_abundance,
                self.mass_spectrum_obj,
                ms_peak,
                ion_type,
                ion_charge,
                adduct_atom,
            )

            all_assigned_indexes.extend(ms_peak_indexes)

        # all_assigned_indexes = MolecularFormulaSearchFilters().filter_isotopologue(all_assigned_indexes, self.mass_spectrum_obj)

        # all_assigned_indexes = MolecularFormulaSearchFilters().filter_kendrick(all_assigned_indexes, self.mass_spectrum_obj)

        # MolecularFormulaSearchFilters().check_min_peaks(all_assigned_indexes, self.mass_spectrum_obj)
        # filter per min peaks per mono isotopic class

    def _run_search_prefiltered(
        self,
        mspeaks,
        query,
        min_abundance,
        ion_type,
        ion_charge,
        adduct_atom,
        search_molfrom,
    ):
        """The run_search peak loop, calling find_formulas only where it can assign.

        Same result as the plain loop when the ppm window is fixed (``error_method``
        not in ``_STATEFUL_ERROR_METHODS``): find_formulas does nothing for a
        candidate outside the window, so each peak gets only the candidates that
        are inside it, in the order get_formulas would list them (nominal m/z
        first, then the neighbouring nominal m/z; database order within each),
        and peaks with none are skipped. Candidate ion m/z and ppm errors use
        the same arithmetic as find_formulas; a sorted mass array and
        ``searchsorted`` replace the per-peak scan.
        """
        settings = self.mass_spectrum_obj.molecular_search_settings
        min_ppm, max_ppm = settings.min_ppm_error, settings.max_ppm_error
        nominal_overlay = 0.1  # get_formulas default

        objs, masses, keys, positions = [], [], [], []
        for key, formulas in query.items():
            for i, formula in enumerate(formulas):
                objs.append(formula)
                keys.append(key)
                positions.append(i)
                masses.append(
                    _candidate_ion_mz(formula, ion_type, ion_charge, adduct_atom)
                    if formula
                    else np.nan  # skipped by find_formulas
                )
        if not objs:
            return
        masses = np.asarray(masses, dtype=float)
        keys = np.asarray(keys)
        positions = np.asarray(positions)
        order = np.argsort(masses, kind="stable")
        sorted_masses = masses[order]

        cache = getattr(self, "_peak_mz_cache", None)
        if cache is not None and cache[0] is mspeaks:
            peak_mz = cache[1]
        else:
            peak_mz = np.array([p.mz_exp for p in mspeaks], dtype=float)

        # candidate mass range per peak, slightly widened; exact error check below
        with np.errstate(divide="ignore", invalid="ignore"):
            d_max = 1 + max_ppm / 1_000_000
            d_min = 1 + min_ppm / 1_000_000
            lo = peak_mz / d_max if d_max > 0 else np.full_like(peak_mz, np.inf)
            hi = peak_mz / d_min if d_min > 0 else np.full_like(peak_mz, np.inf)
        first = np.searchsorted(sorted_masses, lo * (1 - 1e-9), side="left")
        last = np.searchsorted(sorted_masses, hi * (1 + 1e-9), side="right")

        for j in np.flatnonzero((last > first) | ~(peak_mz > 0)):
            ms_peak = mspeaks[j]
            if self.first_hit and ms_peak.is_assigned:
                continue
            mz_exp = ms_peak.mz_exp
            if not mz_exp > 0:
                # zero/negative/NaN m/z: no shortcut, let find_formulas handle it
                self._find_formulas_unfiltered(
                    search_molfrom,
                    query,
                    ms_peak,
                    min_abundance,
                    ion_type,
                    ion_charge,
                    adduct_atom,
                )
                continue
            idx = order[first[j] : last[j]]
            m = masses[idx]
            error = ((mz_exp - m) / m) * 1_000_000
            in_window = (min_ppm <= error) & (error <= max_ppm)
            if not in_window.any():
                continue
            nominal_mz = math.floor(mz_exp)
            defect_mass = mz_exp - nominal_mz
            if defect_mass >= 1 - nominal_overlay:
                neighbour = nominal_mz + 1
            elif defect_mass <= nominal_overlay:
                neighbour = nominal_mz - 1
            else:
                neighbour = None
            k = keys[idx]
            rank = np.where(k == nominal_mz, 0, np.where(k == neighbour, 1, -1))
            keep = in_window & (rank >= 0)
            if not keep.any():
                continue
            idx, rank = idx[keep], rank[keep]
            idx = idx[np.lexsort((positions[idx], rank))]
            search_molfrom.find_formulas(
                [objs[i] for i in idx],
                min_abundance,
                self.mass_spectrum_obj,
                ms_peak,
                ion_type,
                ion_charge,
                adduct_atom,
            )

    def _find_formulas_unfiltered(
        self,
        search_molfrom,
        query,
        ms_peak,
        min_abundance,
        ion_type,
        ion_charge,
        adduct_atom,
    ):
        """find_formulas with the candidate list get_formulas builds (no prefilter)."""
        nominal_mz = ms_peak.nominal_mz_exp
        defect_mass = ms_peak.mz_exp - nominal_mz
        nominal_masses = [nominal_mz]
        if defect_mass >= 1 - 0.1:
            nominal_masses.append(nominal_mz + 1)
        elif defect_mass <= 0.1:
            nominal_masses.append(nominal_mz - 1)
        candidates = []
        for nominal_mass in nominal_masses:
            if nominal_mass in query.keys():
                candidates.extend(query.get(nominal_mass))
        search_molfrom.find_formulas(
            candidates,
            min_abundance,
            self.mass_spectrum_obj,
            ms_peak,
            ion_type,
            ion_charge,
            adduct_atom,
        )

    def run_worker_mass_spectrum(self):
        """Run the molecular formula search on the mass spectrum object."""
        self.run_molecular_formula(
            self.mass_spectrum_obj.sort_by_abundance(),
            print_time=self.mass_spectrum_obj.molecular_search_settings.verbose_processing,
        )

    def run_worker_ms_peaks(self, ms_peaks):
        """Run the molecular formula search on the given list of mass spectrum peaks.

        Parameters
        ----------
        ms_peaks : list of MSPeak
            The list of mass spectrum peaks.
        """
        self.run_molecular_formula(
            ms_peaks,
            print_time=self.mass_spectrum_obj.molecular_search_settings.verbose_processing,
        )

    @staticmethod
    def database_to_dict(
        classe_str_list,
        nominal_mzs,
        mf_search_settings,
        ion_charge,
        sql_db=None,
    ):
        """Convert the database results to a dictionary.

        Parameters
        ----------
        classe_str_list : list
            The list of class strings.
        nominal_mzs : list
            The list of nominal m/z values.
        mf_search_settings : MolecularFormulaSearchSettings
            The molecular formula search settings.
        ion_charge : int
            The ion charge.
        sql_db : MolForm_SQL, optional
            The SQL database object, by default None. If None, a new MolForm_SQL object will be created.

        Returns
        -------
        dict
            The dictionary containing the database results.
        """
        owns_db = sql_db is None
        if owns_db:
            sql_db = MolForm_SQL(url=mf_search_settings.url_database)

        try:
            dict_res = {}

            if mf_search_settings.isProtonated:
                dict_res[Labels.protonated_de_ion] = sql_db.get_dict_by_classes(
                    classe_str_list,
                    Labels.protonated_de_ion,
                    nominal_mzs,
                    ion_charge,
                    mf_search_settings,
                )

            if mf_search_settings.isRadical:
                dict_res[Labels.radical_ion] = sql_db.get_dict_by_classes(
                    classe_str_list,
                    Labels.radical_ion,
                    nominal_mzs,
                    ion_charge,
                    mf_search_settings,
                )

            if mf_search_settings.isAdduct:
                adduct_list = (
                    mf_search_settings.adduct_atoms_neg
                    if ion_charge < 0
                    else mf_search_settings.adduct_atoms_pos
                )
                dict_res[Labels.adduct_ion] = sql_db.get_dict_by_classes(
                    classe_str_list,
                    Labels.adduct_ion,
                    nominal_mzs,
                    ion_charge,
                    mf_search_settings,
                    adducts=adduct_list,
                )

            return dict_res
        finally:
            if owns_db:
                sql_db.close()

    @timeit(print_time=True)
    def run_molecular_formula(self, ms_peaks, **kwargs):
        """Run the molecular formula search on the given list of mass spectrum peaks.

        Parameters
        ----------
        ms_peaks : list of MSPeak
            The list of mass spectrum peaks.
        **kwargs
            Additional keyword arguments.
            Most notably, print_time, which is a boolean flag to indicate whether to print the time
            and passed to the timeit decorator.
        """
        settings = self.mass_spectrum_obj.molecular_search_settings
        # Re-check after possible post-construction mutation of settings fields
        settings.validate_ion_charge_settings()
        # Polarity must come from the mass spectrum (DI often -1 from data).
        # Do not default to +1; LC already requires polarity on the LCMS object.
        polarity_raw = self.mass_spectrum_obj.polarity
        if polarity_raw is None:
            raise ValueError(
                "Mass spectrum polarity must be set from the data before "
                "formula search (e.g. +1 or -1). There is no default polarity."
            )
        try:
            polarity = int(polarity_raw)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                "Mass spectrum polarity must be an integer +1 or -1 "
                f"(got {polarity_raw!r})."
            ) from exc
        if polarity == 0:
            raise ValueError("Mass spectrum polarity must be non-zero (+1 or -1).")
        # Multi-charge formula search: expand absolute min..max (default 1..1).
        # Does not rewrite MSPeak.polarity (remains ±1).
        search_charges = self.ion_charges_for_search(
            polarity,
            min_ion_charge=settings.min_ion_charge,
            max_ion_charge=settings.max_ion_charge,
        )
        min_abundance = self.mass_spectrum_obj.min_abundance
        nominal_mzs = self.mass_spectrum_obj.nominal_mz

        # reset average error, only relevant is average mass error method is being used
        SearchMolecularFormulaWorker(
            find_isotopologues=self.find_isotopologues
        ).reset_error(self.mass_spectrum_obj)

        # check database for all possible molecular formula combinations based on the setting passed to self.mass_spectrum_obj.molecular_search_settings
        classes = MolecularCombinations(self.sql_db).runworker(
            settings, print_time=settings.verbose_processing
        )

        def apply_job(job):
            self.run_search(
                ms_peaks,
                job.candidate_formulas,
                min_abundance,
                job.ion_type,
                job.ion_charge,
                adduct_atom=job.adduct_atom,
            )

        # peak m/z for the candidate prefilter in run_search, read once for all jobs
        self._peak_mz_cache = (
            ms_peaks,
            np.array([p.mz_exp for p in ms_peaks], dtype=float),
        )
        try:
            self._run_formula_search_jobs(
                classes,
                nominal_mzs,
                settings,
                search_charges,
                self.sql_db,
                apply_job,
            )
        finally:
            self._peak_mz_cache = None
        self.sql_db.close()

    def search_mol_formulas(
        self,
        possible_formulas_list: List[MolecularFormula],
        ion_type: str,
        neutral_molform=True,
        find_isotopologues=True,
        adduct_atom=None,
    ) -> List[_MSPeak]:
        """Search for molecular formulas in the mass spectrum.

        Parameters
        ----------
        possible_formulas_list : list of MolecularFormula
            The list of possible molecular formulas.
        ion_type : str
            The ion type.
        neutral_molform : bool, optional
            Flag to indicate whether the molecular formulas are neutral, by default True.
        find_isotopologues : bool, optional
            Flag to indicate whether to find isotopologues, by default True.
        adduct_atom : str, optional
            The adduct atom, by default None.

        Returns
        -------
        list of MSPeak
            The list of mass spectrum peaks with assigned molecular formulas.
        """
        # neutral_molform: some reference files already present the formula on ion mode, for instance, bruker reference files
        #    if that is the case than turn neutral_molform off

        SearchMolecularFormulaWorker(find_isotopologues=find_isotopologues).reset_error(
            self.mass_spectrum_obj
        )

        initial_min_peak_bool = (
            self.mass_spectrum_obj.molecular_search_settings.use_min_peaks_filter
        )
        initial_runtime_kendrick_filter = (
            self.mass_spectrum_obj.molecular_search_settings.use_runtime_kendrick_filter
        )

        # Are the following 3 lines redundant?
        self.mass_spectrum_obj.molecular_search_settings.use_min_peaks_filter = False
        self.mass_spectrum_obj.molecular_search_settings.use_min_peaks_filter = (
            False  # TODO check this line
        )
        self.mass_spectrum_obj.molecular_search_settings.use_runtime_kendrick_filter = (
            False
        )

        possible_formulas_dict_nm = {}

        for mf in possible_formulas_list:
            if neutral_molform:
                # Bin by the nominal m/z of the requested ion hypothesis so
                # candidates land in the same bin run_search looks them up under.
                if ion_type == Labels.radical_ion:
                    nm = int(mf.radical_mz)
                elif ion_type == Labels.adduct_ion and adduct_atom:
                    nm = int(mf.adduct_mz(adduct_atom))
                else:
                    nm = int(mf.protonated_mz)
            else:
                nm = int(mf.mz_nominal_calc)

            if nm in possible_formulas_dict_nm.keys():
                possible_formulas_dict_nm[nm].append(mf)

            else:
                possible_formulas_dict_nm[nm] = [mf]

        min_abundance = self.mass_spectrum_obj.min_abundance

        ion_type = ion_type

        self.run_search(
            self.mass_spectrum_obj,
            possible_formulas_dict_nm,
            min_abundance,
            ion_type,
            self.mass_spectrum_obj.polarity,
            adduct_atom=adduct_atom,
        )

        self.mass_spectrum_obj.molecular_search_settings.use_min_peaks_filter = (
            initial_min_peak_bool
        )
        self.mass_spectrum_obj.molecular_search_settings.use_runtime_kendrick_filter = (
            initial_runtime_kendrick_filter
        )

        mspeaks = [mspeak for mspeak in self.mass_spectrum_obj if mspeak.is_assigned]

        self.sql_db.close()

        return mspeaks


class SearchMolecularFormulaWorker:
    """Class for searching molecular formulas in a mass spectrum.

    Parameters
    ----------
    find_isotopologues : bool, optional
        Flag to indicate whether to find isotopologues, by default True.

    Attributes
    ----------
    find_isotopologues : bool
        Flag to indicate whether to find isotopologues.

    Methods
    -------
    * reset_error().
        Reset the error variables.
    * set_last_error().
        Set the last error.
    * find_formulas().
        Find the formulas.
    * calc_error().
        Calculate the error.
    """

    # TODO add reset error function
    # needs this wraper to pass the class to multiprocessing

    def __init__(self, find_isotopologues=True):
        self.find_isotopologues = find_isotopologues

    def __call__(self, args):
        """Call the find formulas function.

        Parameters
        ----------
        args : tuple
            The arguments.

        Returns
        -------
        list
            The list of mass spectrum peaks with assigned molecular formulas.
        """
        return self.find_formulas(*args)  # ,args[1]

    def reset_error(self, mass_spectrum_obj):
        """Reset the error variables.

        Parameters
        ----------
        mass_spectrum_obj : MassSpectrum
            The mass spectrum object.

        Notes
        -----
        This function resets the error variables for the given mass spectrum object.
        """
        global last_error, last_dif, closest_error, error_average, nbValues
        last_error, last_dif, closest_error, nbValues = 0.0, 0.0, 0.0, 0.0

    def set_last_error(self, error, mass_spectrum_obj):
        """Set the last error.

        Parameters
        ----------
        error : float
            The error.
        mass_spectrum_obj : MassSpectrum
            The mass spectrum object.
        """
        # set the changes to the global variables, not internal ones
        global last_error, last_dif, closest_error, error_average, nbValues

        if mass_spectrum_obj.molecular_search_settings.error_method == "distance":
            dif = error - last_error
            if dif < last_dif:
                last_dif = dif
                closest_error = error
                mass_spectrum_obj.molecular_search_settings.min_ppm_error = (
                    closest_error
                    - mass_spectrum_obj.molecular_search_settings.mz_error_range
                )
                mass_spectrum_obj.molecular_search_settings.max_ppm_error = (
                    closest_error
                    + mass_spectrum_obj.molecular_search_settings.mz_error_range
                )

        elif mass_spectrum_obj.molecular_search_settings.error_method == "lowest":
            if error < last_error:
                mass_spectrum_obj.molecular_search_settings.min_ppm_error = (
                    error - mass_spectrum_obj.molecular_search_settings.mz_error_range
                )
                mass_spectrum_obj.molecular_search_settings.max_ppm_error = (
                    error + mass_spectrum_obj.molecular_search_settings.mz_error_range
                )
                last_error = error

        elif mass_spectrum_obj.molecular_search_settings.error_method == "symmetrical":
            mass_spectrum_obj.molecular_search_settings.min_ppm_error = (
                mass_spectrum_obj.molecular_search_settings.mz_error_average
                - mass_spectrum_obj.molecular_search_settings.mz_error_range
            )
            mass_spectrum_obj.molecular_search_settings.max_ppm_error = (
                mass_spectrum_obj.molecular_search_settings.mz_error_average
                + mass_spectrum_obj.molecular_search_settings.mz_error_range
            )

        elif mass_spectrum_obj.molecular_search_settings.error_method == "average":
            nbValues += 1
            error_average = error_average + ((error - error_average) / nbValues)
            mass_spectrum_obj.molecular_search_settings.min_ppm_error = (
                error_average
                - mass_spectrum_obj.molecular_search_settings.mz_error_range
            )
            mass_spectrum_obj.molecular_search_settings.max_ppm_error = (
                error_average
                + mass_spectrum_obj.molecular_search_settings.mz_error_range
            )

        else:
            # using set mass_spectrum_obj.molecular_search_settings.min_ppm_error  and max_ppm_error range
            pass

        # returns the error based on the selected method at mass_spectrum_obj.molecular_search_settings.method

    @staticmethod
    def calc_error(mz_exp, mz_calc, method="ppm"):
        """Calculate the error.

        Parameters
        ----------
        mz_exp : float
            The experimental m/z value.
        mz_calc : float
            The calculated m/z value.
        method : str, optional
            The method, by default 'ppm'.

        Raises
        -------
        Exception
            If the method is not ppm or ppb.

        Returns
        -------
        float
            The error.
        """

        if method == "ppm":
            multi_factor = 1_000_000

        elif method == "ppb":
            multi_factor = 1_000_000_000

        elif method == "perc":
            multi_factor = 100

        else:
            raise Exception(
                "method needs to be ppm or ppb, you have entered %s" % method
            )

        if mz_exp:
            return ((mz_exp - mz_calc) / mz_calc) * multi_factor

        else:
            raise Exception("Please set mz_calc first")

    def find_formulas(
        self,
        formulas,
        min_abundance,
        mass_spectrum_obj,
        ms_peak,
        ion_type,
        ion_charge,
        adduct_atom=None,
    ):
        """Find the formulas.

        Parameters
        ----------
        formulas : list of MolecularFormula
            The list of molecular formulas.
        min_abundance : float
            The minimum abundance threshold.
        mass_spectrum_obj : MassSpectrum
            The mass spectrum object.
        ms_peak : MSPeak
            The mass spectrum peak.
        ion_type : str
            The ion type.
        ion_charge : int
            The ion charge.
        adduct_atom : str, optional
            The adduct atom, by default None.

        Returns
        -------
        list of MSPeak
            The list of mass spectrum peaks with assigned molecular formulas.

        Notes
        -----
        Uses the closest error the next search (this is not ideal, it needs to use confidence
        metric to choose the right candidate then propagate the error using the error from the best candidate).
        It needs to add s/n to the equation.
        It need optimization to define the mz_error_range within a m/z unit since it is directly proportional
        with the mass, and inversely proportional to the rp. It's not linear, i.e., sigma mass.
        The idea it to correlate sigma to resolving power, signal to noise and sample complexity per mz unit.
        Method='distance'
        """
        mspeak_assigned_index = list()

        min_ppm_error = mass_spectrum_obj.molecular_search_settings.min_ppm_error
        max_ppm_error = mass_spectrum_obj.molecular_search_settings.max_ppm_error

        min_abun_error = mass_spectrum_obj.molecular_search_settings.min_abun_error
        max_abun_error = mass_spectrum_obj.molecular_search_settings.max_abun_error

        # f = open("abundance_error.txt", "a+")
        ms_peak_mz_exp, ms_peak_abundance = ms_peak.mz_exp, ms_peak.abundance
        # min_error = min([pmf.mz_error for pmf in possible_formulas])

        def mass_by_ion_type(possible_formula_obj):
            if ion_type == Labels.protonated_de_ion:
                return possible_formula_obj._protonated_mz(ion_charge)

            elif ion_type == Labels.radical_ion:
                return possible_formula_obj._radical_mz(ion_charge)

            elif ion_type == Labels.adduct_ion and adduct_atom:
                # Positional argument order differs between formula objects
                # and SQL links; keywords are unambiguous.
                return possible_formula_obj._adduct_mz(
                    ion_charge=ion_charge, adduct_atom=adduct_atom
                )

            else:
                # will return externally calculated mz if is set, #use on Bruker Reference list import
                # if the ion type is known the ion mass based on molecular formula ion type
                # if ion type is unknow will return neutral mass
                return possible_formula_obj.mz_calc

        for possible_formula in formulas:
            if possible_formula:
                error = self.calc_error(
                    ms_peak_mz_exp, mass_by_ion_type(possible_formula)
                )

                # error = possible_formula.mz_error

                if min_ppm_error <= error <= max_ppm_error:
                    # update the error

                    self.set_last_error(error, mass_spectrum_obj)

                    # add molecular formula match to ms_peak

                    # get molecular formula dict from sql obj
                    # formula_dict = pickle.loads(possible_formula.mol_formula)

                    formula_dict = possible_formula.to_dict()
                    # create the molecular formula obj to be stored
                    molecular_formula = MolecularFormula(
                        formula_dict,
                        ion_charge,
                        ion_type=ion_type,
                        adduct_atom=adduct_atom,
                    )
                    # add the molecular formula obj to the mspeak obj
                    # add the mspeak obj and it's index for tracking next assignment step

                    if self.find_isotopologues:
                        # calculates isotopologues
                        isotopologues = molecular_formula.isotopologues(
                            min_abundance,
                            ms_peak_abundance,
                            mass_spectrum_obj.dynamic_range,
                        )

                        # search for isotopologues
                        for isotopologue_formula in isotopologues:
                            molecular_formula.expected_isotopologues.append(
                                isotopologue_formula
                            )
                            # move this outside to improve preformace
                            # we need to increase the search space to -+1 m_z
                            first_index, last_index = (
                                mass_spectrum_obj.get_nominal_mz_first_last_indexes(
                                    isotopologue_formula.mz_nominal_calc
                                )
                            )

                            for ms_peak_iso in mass_spectrum_obj[
                                first_index:last_index
                            ]:
                                error = self.calc_error(
                                    ms_peak_iso.mz_exp, isotopologue_formula.mz_calc
                                )

                                if min_ppm_error <= error <= max_ppm_error:
                                    # need to define error distribution for abundance measurements

                                    # if mass_spectrum_obj.is_centroid:

                                    abundance_error = self.calc_error(
                                        isotopologue_formula.abundance_calc,
                                        ms_peak_iso.abundance,
                                        method="perc",
                                    )

                                    # area_error = self.calc_error(ms_peak.area, ms_peak_iso.area, method='perc')

                                    # margin of error was set empirically/ needs statistical calculation
                                    #  of margin of error for the measurement of the abundances
                                    if (
                                        min_abun_error
                                        <= abundance_error
                                        <= max_abun_error
                                    ):
                                        # update the error

                                        self.set_last_error(error, mass_spectrum_obj)

                                        # isotopologue_formula.mz_error = error

                                        # isotopologue_formula.area_error = area_error

                                        # isotopologue_formula.abundance_error = abundance_error

                                        isotopologue_formula.mspeak_index_mono_isotopic = ms_peak.index

                                        mono_isotopic_formula_index = len(ms_peak)

                                        isotopologue_formula.mspeak_index_mono_isotopic = ms_peak.index

                                        isotopologue_formula.mono_isotopic_formula_index = mono_isotopic_formula_index

                                        # add mspeaks isotopologue index to the mono isotopic MolecularFormula obj and the respective formula position

                                        # add molecular formula match to ms_peak
                                        x = ms_peak_iso.add_molecular_formula(
                                            isotopologue_formula
                                        )

                                        molecular_formula.mspeak_mf_isotopologues_indexes.append(
                                            (ms_peak_iso.index, x)
                                        )
                                        # add mspeaks mono isotopic index to the isotopologue MolecularFormula obj

                    y = ms_peak.add_molecular_formula(molecular_formula)

                    mspeak_assigned_index.append((ms_peak.index, y))

        return mspeak_assigned_index


class SearchMolecularFormulasLC:
    """Class for searching molecular formulas in a LC object.

    Parameters
    ----------
    lcms_obj : LCMSBase
        The LCMSBase object.
    sql_db : MolForm_SQL, optional
        The SQL database object, by default None.
    first_hit : bool, optional
        Flag to indicate whether to skip peaks that already have a molecular formula assigned, by default False.
    find_isotopologues : bool, optional
        Flag to indicate whether to find isotopologues, by default True.

    Methods
    -------

    * search_spectra_against_candidates().
        Search a list of mass spectra against a list of candidate formulas with a given ion type, charge, and optional adduct_atom.
    * bulk_run_molecular_formula_search().
        Run the molecular formula search on the given list of mass spectra.
        Pulls the settings from the LCMSBase object to set ion type and charge to search for.
    * run_mass_feature_search().
        Run the molecular formula search on mass features.
        Calls bulk_run_molecular_formula_search() with specified mass spectra and mass peaks.
    * run_untargeted_worker_ms1().
        Run untargeted molecular formula search on the ms1 mass spectrum.
        DEPRECATED: use run_mass_feature_search() or bulk_run_molecular_formula_search() instead.
    * run_target_worker_ms1().
        Run targeted molecular formula search on the ms1 mass spectrum.
        DEPRECATED: use run_mass_feature_search() or bulk_run_molecular_formula_search() instead.
    """

    def __init__(self, lcms_obj, sql_db=None, first_hit=False, find_isotopologues=True):
        self.first_hit = first_hit

        self.find_isotopologues = find_isotopologues

        self.lcms_obj = lcms_obj

        # Catch in-place usedAtoms mutations after settings construction
        validate_used_atoms_keys(
            self.lcms_obj.parameters.mass_spectrum["ms1"].molecular_search.usedAtoms
        )

        if not sql_db:
            self.sql_db = MolForm_SQL(
                url=self.lcms_obj.parameters.mass_spectrum[
                    "ms1"
                ].molecular_search.url_database
            )

        else:
            self.sql_db = sql_db

    def search_spectra_against_candidates(
        self,
        mass_spectrum_list,
        ms_peaks_list,
        candidate_formulas,
        ion_type,
        ion_charge,
        adduct_atom=None,
    ):
        """Search a list of mass spectra against a list of candidate formulas with a given ion type and charge.

        Parameters
        ----------
        mass_spectrum_list : list of MassSpectrum
            The list of mass spectra to perform the search on.
        ms_peaks_list : list of lists of MSPeak objects
            The list of mass spectrum peaks to search within each mass spectrum.
        candidate_formulas : dict
            The candidate formulas.
        ion_type : str
            The ion type.
        ion_charge : int
            signed ion charge used for the candidate formulas.
        adduct_atom : str, optional
            The adduct atom, by default None.

        Notes
        -----
        This function is designed to be used with the bulk_run_molecular_formula_search function.
        """
        for mass_spectrum, ms_peaks in zip(mass_spectrum_list, ms_peaks_list):
            single_ms_search = SearchMolecularFormulas(
                mass_spectrum,
                sql_db=self.sql_db,
                first_hit=self.first_hit,
                find_isotopologues=self.find_isotopologues,
            )
            single_ms_search.run_search(
                ms_peaks,
                candidate_formulas,
                mass_spectrum.min_abundance,
                ion_type,
                ion_charge,
                adduct_atom=adduct_atom,
            )

    def bulk_run_molecular_formula_search(
        self, mass_spectrum_list, ms_peaks_list, mass_spectrum_setting_key="ms1"
    ):
        """Run the molecular formula search on the given list of mass spectra.

        Uses ``min_ion_charge`` / ``max_ion_charge`` from molecular search settings
        to search each peak at every signed charge in that absolute range
        (defaults 1..1 = single-charge). Does not determine or rewrite peak
        ``polarity``; assignment charge is on each ``MolecularFormula``.

        Parameters
        ----------
        mass_spectrum_list : list of MassSpectrum
            The list of mass spectra to search.
        ms_peaks_list : list of lists of MSPeak objects
            The mass peaks to perform molecular formula search within each mass spectrum
        mass_spectrum_setting_key : str, optional
            The mass spectrum setting key, by default 'ms1'.
            This is used to get the appropriate molecular search settings from the LCMSBase object
        """
        if self.lcms_obj.polarity not in ("positive", "negative"):
            raise ValueError("Polarity must be either 'positive' or 'negative'")

        # Check that the length of the mass spectrum list and the ms_peaks list are the same
        if len(mass_spectrum_list) != len(ms_peaks_list):
            raise ValueError(
                "The length of the mass spectrum list and the ms_peaks list must be the same"
            )

        mol_settings = self.lcms_obj.parameters.mass_spectrum[
            mass_spectrum_setting_key
        ].molecular_search
        # Re-check after possible post-construction mutation of settings fields
        mol_settings.validate_ion_charge_settings()
        search_charges = SearchMolecularFormulas.ion_charges_for_search(
            self.lcms_obj.polarity,
            min_ion_charge=mol_settings.min_ion_charge,
            max_ion_charge=mol_settings.max_ion_charge,
        )

        nominal_mzs = [x.nominal_mz for x in mass_spectrum_list]
        nominal_mzs = list(set([item for sublist in nominal_mzs for item in sublist]))

        # reset average error, only relevant if average mass error method is being used
        SearchMolecularFormulaWorker(
            find_isotopologues=self.find_isotopologues
        ).reset_error(mass_spectrum_list[0])

        # check database for all possible molecular formula combinations based on the setting passed to self.mass_spectrum_obj.molecular_search_settings
        classes = MolecularCombinations(self.sql_db).runworker(
            mol_settings, print_time=mol_settings.verbose_processing
        )

        try:

            def apply_job(job):
                self.search_spectra_against_candidates(
                    mass_spectrum_list=mass_spectrum_list,
                    ms_peaks_list=ms_peaks_list,
                    candidate_formulas=job.candidate_formulas,
                    ion_type=job.ion_type,
                    ion_charge=job.ion_charge,
                    adduct_atom=job.adduct_atom,
                )

            SearchMolecularFormulas._run_formula_search_jobs(
                classes,
                nominal_mzs,
                mol_settings,
                search_charges,
                self.sql_db,
                apply_job,
            )
        finally:
            self.sql_db.close()

    def run_mass_feature_search(self):
        """Run the molecular formula search on the mass features.

        Calls bulk_run_molecular_formula_search() with specified mass spectra and mass peaks.
        Multi-charge range comes from molecular search ``min_ion_charge`` /
        ``max_ion_charge``. Peak ``polarity`` is not rewritten.
        """
        mass_features_df = self.lcms_obj.mass_features_to_df()

        # Get the list of mass spectrum (and peaks to search with each mass spectrum) for all mass features
        scan_list = mass_features_df.apex_scan.unique()
        mass_spectrum_list = [self.lcms_obj._ms[x] for x in scan_list]
        ms_peaks = []
        for scan in scan_list:
            mf_df_scan = mass_features_df[mass_features_df.apex_scan == scan]
            peaks_to_search = [
                self.lcms_obj.mass_features[x].ms1_peak
                for x in mf_df_scan.index.tolist()
            ]
            ms_peaks.append(peaks_to_search)

        # Run the molecular formula search
        self.bulk_run_molecular_formula_search(mass_spectrum_list, ms_peaks)

    def run_untargeted_worker_ms1(self):
        """Run untargeted molecular formula search on the ms1 mass spectrum."""
        raise NotImplementedError(
            "run_untargeted_worker_ms1 search is not implemented in CoreMS 3.0 and greater"
        )

    def run_target_worker_ms1(self):
        """Run targeted molecular formula search on the ms1 mass spectrum."""
        raise NotImplementedError(
            "run_target_worker_ms1 formula search is not yet implemented in CoreMS 3.0 and greater"
        )
