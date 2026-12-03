import matplotlib

matplotlib.use("Agg", force=True)

import pytest
import os
import shutil
from pathlib import Path
from urllib.request import Request, urlopen

from corems.transient.input.brukerSolarix import ReadBrukerSolarix
from corems.encapsulation.factory.parameters import MSParameters
from corems.mass_spectra.input.rawFileReader import ImportMassSpectraThermoMSFileReader


LIPIDOMICS_SQLITE_URL = (
    "https://github.com/EMSL-Computing/CoreMS/releases/download/"
    "v4.1.0/202412_lipid_ref.sqlite"
)
# Reject redirect pages and truncated downloads. The real library is ~970 MB.
LIPIDOMICS_SQLITE_MIN_BYTES = 100_000_000


def pytest_addoption(parser):
    parser.addoption(
        "--skip-lipidomics-db",
        action="store_true",
        default=False,
        help="Skip tests that require the lipidomics sqlite library.",
    )
    parser.addoption(
        "--skip-molecular-db",
        action="store_true",
        default=False,
        help="Skip tests that require the molecular formula database (postgres).",
    )


def pytest_configure(config):
    config.addinivalue_line(
        "markers",
        "lipidomics_db: mark test as requiring the lipidomics sqlite library",
    )
    config.addinivalue_line(
        "markers",
        "molecular_db: mark test as requiring the molecular formula database",
    )


def pytest_collection_modifyitems(config, items):
    skip_lipid = config.getoption("--skip-lipidomics-db")
    skip_molform = config.getoption("--skip-molecular-db")
    if not skip_lipid and not skip_molform:
        return

    lipid_skip = pytest.mark.skip(reason="skipped by --skip-lipidomics-db")
    molform_skip = pytest.mark.skip(reason="skipped by --skip-molecular-db")
    for item in items:
        if skip_lipid and "lipidomics_db" in item.keywords:
            item.add_marker(lipid_skip)
        if skip_molform and "molecular_db" in item.keywords:
            item.add_marker(molform_skip)


def _is_lipidomics_sqlite(path):
    """True when ``path`` is a large file with a SQLite header.

    A redirect page saved by a failed download is small and does not start
    with the SQLite magic, so it is not treated as the lipid library.
    """
    candidate = Path(path)
    if not candidate.is_file() or candidate.stat().st_size < LIPIDOMICS_SQLITE_MIN_BYTES:
        return False
    with candidate.open("rb") as handle:
        return handle.read(15) == b"SQLite format 3"


def _download_lipidomics_db(destination):
    destination.parent.mkdir(parents=True, exist_ok=True)
    request = Request(LIPIDOMICS_SQLITE_URL, headers={"User-Agent": "corems"})
    with urlopen(request, timeout=300) as response:
        with open(destination, "wb") as out_file:
            shutil.copyfileobj(response, out_file)
    if not _is_lipidomics_sqlite(destination):
        destination.unlink(missing_ok=True)
        raise RuntimeError(
            f"Download is not a SQLite database: {LIPIDOMICS_SQLITE_URL}"
        )


@pytest.fixture
def mass_spectrum_ftms(bruker_transient):
    """Creates a mass spectrum object to be used in the tests"""
    # Instantiate the mass spectrum object
    mass_spectrum = bruker_transient.get_mass_spectrum(
        plot_result=False, auto_process=False, keep_profile=True
    )
    mass_spectrum.parameters = MSParameters(use_defaults=True)
    # Process the mass spectrum
    mass_spectrum.process_mass_spec()

    return mass_spectrum


@pytest.fixture
def ref_file_location():
    """Returns the location of the reference file for calibration for the tests"""
    return Path.cwd() / "tests/tests_data/ftms/srfa_bruker_solarix_direct_infusion/SRFA.ref"


@pytest.fixture
def ftms_file_location():
    """Returns the location of the FTMS file for the tests"""
    return Path.cwd() / "tests/tests_data/ftms/srfa_bruker_solarix_direct_infusion/ESI_NEG_SRFA.d/"


@pytest.fixture
def bruker_transient(ftms_file_location):
    """Returns the transient object for the FTMS file"""
    bruker_reader = ReadBrukerSolarix(ftms_file_location)
    bruker_transient = bruker_reader.get_transient()

    return bruker_transient


@pytest.fixture(scope="module")
def lcms_obj():
    """Returns an LCMS object for the tests"""
    file_raw = (
        Path.cwd()
        / "tests/tests_data/lcms/"
        / "Blanch_Nat_Lip_C_12_AB_M_17_NEG_25Jan18_Brandi-WCSH5801.raw"
    )
    parser = ImportMassSpectraThermoMSFileReader(file_raw)
    instrument_info = parser.get_instrument_info()
    assert instrument_info['model'] == "Orbitrap Velos Pro"
    creation_time = parser.get_creation_time()
    assert creation_time.year == 2018

    # Instatiate lc-ms data object using parser and pull in ms1 spectra into dataframe (without storing as MassSpectrum objects to save memory)
    myLCMSobj = parser.get_lcms_obj(spectra="ms1")

    return myLCMSobj


@pytest.fixture
def msp_file_location():
    """Returns the location of the msp file for the tests"""
    return Path.cwd() / "tests/tests_data/lcms/test_db.msp"


@pytest.fixture
def postgres_database():
    """Returns the location of the postgres database for the tests"""
    # Change this if running locally or the DB is running in a different location
    # Try to use postgres first (for CI/CD), fall back to sqlite3 (local)
    import socket
    try:
        # Test if postgres hostname is reachable
        socket.gethostbyname('postgres')
        return "postgresql+psycopg://coremsdb:coremsmolform@postgres:5432/molformula"  ## Git CI/CD Build Pipeline
    except socket.gaierror:
        # Fall back to sqlite3 for local testing when postgres is not available
        return "" ## sqlite3 database (local)


@pytest.fixture(scope="session")
def lipidomics_sqlite_path(pytestconfig):
    """Returns a local sqlite path for lipidomics library searches.

    The fixture auto-downloads the sqlite file for local runs unless
    disabled by --skip-lipidomics-db or COREMS_LIPIDOMICS_AUTO_DOWNLOAD=0.
    """

    env_path = os.getenv("COREMS_LIPIDOMICS_SQLITE_PATH")
    sqlite_path = (
        Path(env_path).expanduser()
        if env_path
        else Path.cwd() / "tests/tests_data/lcms/202412_lipid_ref.sqlite"
    )

    if sqlite_path.exists() and not _is_lipidomics_sqlite(sqlite_path):
        sqlite_path.unlink()

    if _is_lipidomics_sqlite(sqlite_path):
        return sqlite_path

    if pytestconfig.getoption("--skip-lipidomics-db"):
        pytest.skip("lipidomics sqlite database unavailable and skip option set")

    auto_download = os.getenv("COREMS_LIPIDOMICS_AUTO_DOWNLOAD", "1").lower()
    if auto_download in {"0", "false", "no"}:
        pytest.skip(
            "lipidomics sqlite database missing and auto-download disabled. "
            f"Download from {LIPIDOMICS_SQLITE_URL}"
        )

    try:
        _download_lipidomics_db(sqlite_path)
    except Exception as exc:
        if os.getenv("CI"):
            raise RuntimeError(
                "Failed to download lipidomics sqlite database for CI run"
            ) from exc
        pytest.skip(
            "failed to download lipidomics sqlite database. "
            f"Download manually from {LIPIDOMICS_SQLITE_URL}. Error: {exc}"
        )

    return sqlite_path
