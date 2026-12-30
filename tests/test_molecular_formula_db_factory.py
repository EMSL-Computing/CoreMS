import os
import uuid
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest
from sqlalchemy import create_engine, text
from sqlalchemy.engine.url import make_url
from sqlalchemy.exc import SQLAlchemyError

from corems.encapsulation.constant import Labels
from corems.molecular_id.factory.EI_SQL import EI_LowRes_SQLite
from corems.molecular_id.factory.MolecularLookupTable import (
    MolecularCombinations,
    insert_database_worker,
)
from corems.molecular_id.factory.molecularSQL import (
    POSTGRES_MAX_BIND_PARAMS,
    CarbonHydrogen,
    HeteroAtoms,
    MolecularFormulaLink,
    MolForm_SQL,
    psycopg3_url,
)
from corems.molecular_id.input.nistMSI import ReadNistMSI
from corems.encapsulation.factory.processingSetting import (
    MolecularFormulaSearchSettings,
)


def test_nist_to_sql():

    file_location = Path.cwd() / "tests/tests_data/gcms/" / "PNNLMetV20191015.MSL"

    sqlLite_obj = ReadNistMSI(file_location).get_sqlLite_obj()

    try:
        response = sqlLite_obj.query_min_max_ri((1637.30, 1638.30))
        assert len(response) == 6

        response = sqlLite_obj.query_min_max_rt((17.111, 18.111))
        assert len(response) == 137

        response = sqlLite_obj.query_min_max_ri_and_rt(
            (1637.30, 1638.30), (17.111, 18.111)
        )
        assert len(response) == 6
    finally:
        sqlLite_obj.session.close()
        sqlLite_obj.engine.dispose()


def test_query_sql(tmp_path):
    url = f"sqlite:///{tmp_path / 'molformulas.sqlite'}"
    build = MolecularFormulaSearchSettings(
        url_database=url,
        usedAtoms={"C": (10, 12), "H": (12, 20), "O": (2, 2)},
        verbose_processing=False,
    )
    query = MolecularFormulaSearchSettings(verbose_processing=False)
    sqldb = MolForm_SQL(url=url)
    try:
        MolecularCombinations(sqldb).runworker(build, print_time=False)
        link = sqldb.session.query(MolecularFormulaLink).first()
        classe = link.heteroAtoms.name
        nominal = int(link._protonated_mz(1))
        results = sqldb.get_dict_by_classes(
            [classe], Labels.protonated_de_ion, [nominal], +1, query
        )
        matches = results[classe][nominal]
        assert matches
        assert all(formula.to_dict()["O"] == 2 for formula in matches)
        assert all(int(formula._protonated_mz(1)) == nominal for formula in matches)

        missed = sqldb.get_dict_by_classes(
            [classe], Labels.protonated_de_ion, [nominal + 1000], +1, query
        )
        assert classe not in missed
    finally:
        sqldb.close()


def test_dict_by_classes_records_match_orm_rows(tmp_path):
    """get_dict_by_classes returns FormulaRecord rows; each must equal its ORM row."""
    url = f"sqlite:///{tmp_path / 'molformulas.sqlite'}"
    build = MolecularFormulaSearchSettings(
        url_database=url,
        usedAtoms={"C": (10, 12), "H": (12, 20), "O": (0, 2)},
        verbose_processing=False,
    )
    query = MolecularFormulaSearchSettings(verbose_processing=False)
    sqldb = MolForm_SQL(url=url)
    try:
        MolecularCombinations(sqldb).runworker(build, print_time=False)
        links = sqldb.session.query(MolecularFormulaLink).all()
        classes = sorted({link.classe for link in links})
        assert '{"HC": ""}' in classes
        nominals = sorted({int(link._protonated_mz(-1)) for link in links})
        results = sqldb.get_dict_by_classes(
            classes, Labels.protonated_de_ion, nominals, -1, query
        )
        records = [f for by_mz in results.values() for fs in by_mz.values() for f in fs]
        assert records
        for rec in records:
            orm = sqldb.session.get(
                MolecularFormulaLink, (rec.heteroAtoms_id, rec.carbonHydrogen_id)
            )
            for attr in ("mass", "DBE", "C", "H", "classe"):
                assert getattr(rec, attr) == getattr(orm, attr)
            assert rec.to_dict() == orm.to_dict()
            assert rec.formula_string == orm.formula_string
            assert rec.classe_string == orm.classe_string
            assert rec.carbonHydrogen.id == orm.carbonHydrogen.id
            assert rec.heteroAtoms.name == orm.heteroAtoms.name
            for z in (-2, -1, 1, 2):
                assert rec._protonated_mz(z) == orm._protonated_mz(z)
                assert rec._radical_mz(z) == orm._radical_mz(z)
                assert rec._adduct_mz(z, "Cl") == orm._adduct_mz(z, "Cl")
    finally:
        sqldb.close()


def test_adduct_query_filters_each_atom_independently(tmp_path):
    """The SQL-side ("normal") adduct filter must not carry over between atoms (#301).

    The SQLite path filters nominal m/z in Python; forcing ``type = "normal"`` on
    the same database runs the Postgres-style SQL ``floor(...) IN`` filter instead.
    Both must return the same Br adducts even when the Cl adduct nominal m/z of
    those formulas is not among the requested nominal m/z values.
    """
    url = f"sqlite:///{tmp_path / 'molformulas.sqlite'}"
    build = MolecularFormulaSearchSettings(
        url_database=url,
        usedAtoms={"C": (1, 20), "H": (4, 40), "O": (0, 4)},
        verbose_processing=False,
    )
    query = MolecularFormulaSearchSettings(verbose_processing=False)
    sqldb = MolForm_SQL(url=url)
    try:
        MolecularCombinations(sqldb).runworker(build, print_time=False)
        links = sqldb.session.query(MolecularFormulaLink).all()
        classes = sorted({link.classe for link in links})
        nominal_mzs = sorted({int(link._adduct_mz(-1, "Br")) for link in links})
        # some formulas must have their Cl adduct outside nominal_mzs, or the
        # test cannot detect filters accumulating across atoms
        assert any(int(link._adduct_mz(-1, "Cl")) not in nominal_mzs for link in links)

        def br_formulas():
            results = sqldb.get_dict_by_classes(
                classes, Labels.adduct_ion, nominal_mzs, -1, query, adducts=["Cl", "Br"]
            )
            return {
                (classe, mz): sorted(f.formula_string for f in formulas)
                for classe, by_mz in results["Br"].items()
                for mz, formulas in by_mz.items()
            }

        assert sqldb.type == "sqlite"
        expected = br_formulas()
        assert expected
        sqldb.type = "normal"
        assert br_formulas() == expected
    finally:
        sqldb.close()


@pytest.mark.parametrize(
    "url, password, query",
    [
        (
            "postgresql://user:pass@host:5432/db?sslmode=require",
            "pass",
            {"sslmode": "require"},
        ),
        ("postgres://user:pass@host:5432/db", "pass", {}),
        ("postgresql+psycopg2://user:p%40ss@host:5432/db", "p@ss", {}),
    ],
)
def test_legacy_postgres_url_uses_psycopg(url, password, query):
    parsed = make_url(psycopg3_url(url))
    assert parsed.drivername == "postgresql+psycopg"
    assert (
        parsed.username,
        parsed.password,
        parsed.host,
        parsed.port,
        parsed.database,
    ) == (
        "user",
        password,
        "host",
        5432,
        "db",
    )
    assert dict(parsed.query) == query


@pytest.mark.parametrize(
    "url",
    [
        "postgresql+psycopg://user:pass@host/db",
        "postgresql+pg8000://user:pass@host/db",
        "sqlite:///db/molformula.db",
        None,
        "",
        "None",
        "False",
    ],
)
def test_non_legacy_urls_are_unchanged(url):
    assert psycopg3_url(url) == url


def test_formula_engines_rewrite_postgres_and_leave_sqlite():
    mol = MolForm_SQL.__new__(MolForm_SQL)
    with patch("corems.molecular_id.factory.molecularSQL.create_engine") as create:
        create.return_value = MagicMock()
        mol.init_engine("postgresql+psycopg2://user:pass@host:5432/db")
        parsed = make_url(create.call_args.args[0])
        assert parsed.drivername == "postgresql+psycopg"
        assert parsed.password == "pass"
        assert create.call_args.kwargs["isolation_level"] == "AUTOCOMMIT"

        create.reset_mock()
        mol.init_engine("sqlite:///db/molformula.db")
        assert create.call_args.args[0] == "sqlite:///db/molformula.db"
        assert "isolation_level" not in create.call_args.kwargs

        create.reset_mock()
        create.return_value.connect.return_value = MagicMock()
        mol.initiate_database("postgresql://user:pass@host:5432/postgres", "molformula")
        assert make_url(create.call_args.args[0]).drivername == "postgresql+psycopg"

    ei = EI_LowRes_SQLite.__new__(EI_LowRes_SQLite)
    with patch("corems.molecular_id.factory.EI_SQL.create_engine") as create:
        create.return_value = MagicMock()
        ei.init_engine("postgresql+psycopg2://user:pass@host:5432/lowres")
        assert make_url(create.call_args.args[0]).drivername == "postgresql+psycopg"
        assert create.call_args.kwargs["poolclass"].__name__ == "QueuePool"

    with (
        patch(
            "corems.molecular_id.factory.MolecularLookupTable.create_engine"
        ) as create,
        patch(
            "corems.molecular_id.factory.MolecularLookupTable.sessionmaker"
        ) as sessionmaker,
    ):
        create.return_value = MagicMock()
        sessionmaker.return_value.return_value = MagicMock()
        insert_database_worker(([], "postgres://user:pass@host:5432/db"))
        assert make_url(create.call_args.args[0]).drivername == "postgresql+psycopg"
        assert create.call_args.kwargs["isolation_level"] == "AUTOCOMMIT"


INSERTED_TABLES = [
    HeteroAtoms.__table__,
    CarbonHydrogen.__table__,
    MolecularFormulaLink.__table__,
]


def _mol_sql_for(url):
    mol = MolForm_SQL.__new__(MolForm_SQL)
    with patch("corems.molecular_id.factory.molecularSQL.create_engine"):
        mol.init_engine(url)
    return mol


@pytest.mark.parametrize("table", INSERTED_TABLES, ids=lambda t: t.name)
def test_postgres_insert_chunks_fit_bind_parameter_limit(table):
    """Issue #313: psycopg rejects statements with more than 65535 parameters."""
    mol = _mol_sql_for("postgresql+psycopg://user:pass@host:5432/db")
    assert mol.insert_chunk_size(table) * len(table.columns) <= POSTGRES_MAX_BIND_PARAMS

    sqlite = _mol_sql_for("sqlite:///db/molformula.db")
    assert sqlite.insert_chunk_size(table) == sqlite.chunks_count


def _build_then_widen_h(url):
    """Build a small formula DB, then widen H so add_carbonsHydrogens inserts
    more than 16383 MolecularFormulaLink rows for the existing classes."""
    settings = MolecularFormulaSearchSettings(
        url_database=url,
        usedAtoms={"C": (1, 60), "H": (4, 10), "O": (0, 6), "N": (0, 1)},
        verbose_processing=False,
    )
    sqldb = MolForm_SQL(url=url)
    try:
        MolecularCombinations(sqldb).runworker(settings, print_time=False)
        before = sqldb.session.query(MolecularFormulaLink).count()
        settings.usedAtoms["H"] = (2, 120)
        MolecularCombinations(sqldb).runworker(settings, print_time=False)
        after = sqldb.session.query(MolecularFormulaLink).count()
    finally:
        sqldb.close()
    return before, after


@pytest.fixture
def throwaway_postgres_url():
    """URL of a new, empty Postgres database, dropped after the test.

    The server comes from COREMS_DATABASE_URL when it is a Postgres URL, else
    the local development server. Skips if neither is reachable.
    """
    server = os.environ.get("COREMS_DATABASE_URL", "")
    if not server.startswith("postgres"):
        server = (
            "postgresql+psycopg://coremsappdb:coremsapppnnl@localhost:5432/coremsapp"
        )
    server = psycopg3_url(server)
    name = f"corems_test_{uuid.uuid4().hex[:12]}"
    admin = create_engine(server, isolation_level="AUTOCOMMIT")
    try:
        with admin.connect() as conn:
            conn.execute(text(f"CREATE DATABASE {name}"))
    except SQLAlchemyError as e:
        admin.dispose()
        pytest.skip(f"No Postgres available to create a test database: {e}")
    try:
        yield make_url(server).set(database=name).render_as_string(hide_password=False)
    finally:
        with admin.connect() as conn:
            conn.execute(text(f"DROP DATABASE IF EXISTS {name} WITH (FORCE)"))
        admin.dispose()


@pytest.mark.molecular_db
def test_postgres_add_carbons_hydrogens_inserts_more_rows_than_parameter_limit(
    throwaway_postgres_url, tmp_path
):
    """Issue #313: widening H on an existing Postgres DB must not exceed psycopg's
    parameter limit, and must insert the same links as SQLite."""
    pg_before, pg_after = _build_then_widen_h(throwaway_postgres_url)
    assert pg_after - pg_before > POSTGRES_MAX_BIND_PARAMS // 4

    sqlite_url = f"sqlite:///{tmp_path / 'molformulas.sqlite'}"
    assert (pg_before, pg_after) == _build_then_widen_h(sqlite_url)
