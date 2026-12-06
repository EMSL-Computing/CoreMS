import os

import pandas as pd

from corems.mass_spectrum.output.export import (
    HighResMassSpecExport,
    drop_duplicate_rows,
)


def test_export_mass_spectrum(mass_spectrum_ftms):

    exportMS = HighResMassSpecExport('NEG_ESI_SRFA_CoreMS', mass_spectrum_ftms)

    exportMS._output_type = 'excel'
    exportMS.save()
    # Check that the file was created and remove it
    assert os.path.exists('NEG_ESI_SRFA_CoreMS.xlsx')
    os.remove('NEG_ESI_SRFA_CoreMS.xlsx')
    os.remove('NEG_ESI_SRFA_CoreMS.json')

    exportMS._output_type = 'csv'
    exportMS.save()
    assert os.path.exists('NEG_ESI_SRFA_CoreMS.csv')
    os.remove('NEG_ESI_SRFA_CoreMS.csv')
    os.remove('NEG_ESI_SRFA_CoreMS.json')

    exportMS._output_type = 'pandas'
    exportMS.save()
    assert os.path.exists('NEG_ESI_SRFA_CoreMS.pkl')
    os.remove('NEG_ESI_SRFA_CoreMS.pkl')
    os.remove('NEG_ESI_SRFA_CoreMS.json')

    exportMS._output_type = 'parquet'
    exportMS.save()
    assert os.path.exists('NEG_ESI_SRFA_CoreMS.parquet')
    parquet_df = pd.read_parquet('NEG_ESI_SRFA_CoreMS.parquet')
    assert parquet_df.shape[0] > 10
    assert 'm/z' in parquet_df.columns
    os.remove('NEG_ESI_SRFA_CoreMS.parquet')
    os.remove('NEG_ESI_SRFA_CoreMS.json')

    exportMS._output_type = 'hdf5'
    exportMS.save()
    assert os.path.exists('NEG_ESI_SRFA_CoreMS.hdf5')
    os.remove('NEG_ESI_SRFA_CoreMS.hdf5')

    df = exportMS.get_pandas_df()
    assert df.shape[0] > 10
    json_dump1 = exportMS.to_json()

    mass_spectrum_ftms.to_excel('NEG_ESI_SRFA_CoreMS')
    assert os.path.exists('NEG_ESI_SRFA_CoreMS.xlsx')
    os.remove('NEG_ESI_SRFA_CoreMS.xlsx')
    os.remove('NEG_ESI_SRFA_CoreMS.json')
    df = mass_spectrum_ftms.to_dataframe()
    assert df.shape[0] > 10

    json_dump = mass_spectrum_ftms.to_json()
    assert len(json_dump) > 10
    assert json_dump1 == json_dump

    mass_spectrum_ftms.molecular_search_settings.output_score_method = "prob_score"
    mass_spectrum_ftms.to_csv('NEG_ESI_SRFA_CoreMS_prob_score')
    assert os.path.exists('NEG_ESI_SRFA_CoreMS_prob_score.csv')
    os.remove('NEG_ESI_SRFA_CoreMS_prob_score.csv')
    os.remove('NEG_ESI_SRFA_CoreMS_prob_score.json')

    mass_spectrum_ftms.to_pandas('NEG_ESI_SRFA_CoreMS')
    assert os.path.exists('NEG_ESI_SRFA_CoreMS.pkl')
    os.remove('NEG_ESI_SRFA_CoreMS.pkl')
    os.remove('NEG_ESI_SRFA_CoreMS.json')

    mass_spectrum_ftms.to_parquet('NEG_ESI_SRFA_CoreMS')
    assert os.path.exists('NEG_ESI_SRFA_CoreMS.parquet')
    parquet_df = pd.read_parquet('NEG_ESI_SRFA_CoreMS.parquet')
    assert parquet_df.shape[0] > 10
    assert 'm/z' in parquet_df.columns
    assert 'Peak Height' in parquet_df.columns
    os.remove('NEG_ESI_SRFA_CoreMS.parquet')
    os.remove('NEG_ESI_SRFA_CoreMS.json')


def test_drop_duplicate_rows_matches_list_scan():
    """The linear dedup returns what the old quadratic list scan returned."""
    nan = float("nan")
    rows = [
        {"Index": 1, "m/z": 200.1, "Molecular Formula": "C10 H10 O4"},
        {"Index": 2, "m/z": 300.2, "Heteroatom Class": "unassigned", "S/N": nan},
        {"Index": 1, "m/z": 200.1, "Molecular Formula": "C10 H10 O4"},  # duplicate
        {"m/z": 200.1, "Index": 1, "Molecular Formula": "C10 H10 O4"},  # key order
        {"Index": 1, "m/z": 200.1, "Molecular Formula": "C10 H12 O4"},  # differs
        {"Index": 2, "m/z": 300.2, "Heteroatom Class": "unassigned", "S/N": nan},
        {"Index": 3, "m/z": 400.3, "Adduct": ["Cl"]},  # unhashable value
        {"Index": 3, "m/z": 400.3, "Adduct": ["Cl"]},
    ]
    expected = []
    [expected.append(x) for x in rows if x not in expected]

    result = drop_duplicate_rows(rows)

    assert len(result) == len(expected) == 4
    assert all(a is b for a, b in zip(result, expected))

