__author__ = "Yuri E. Corilo"
__date__ = "Dec 14, 2010"


import csv
import json
import re
import uuid
import warnings
from datetime import datetime, timezone
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from openpyxl import load_workbook
from pandas import DataFrame, ExcelWriter, read_excel

from corems import __version__, corems_md5
from corems.encapsulation.output import parameter_to_dict
from corems.encapsulation.output.parameter_to_json import (
    dump_lcms_settings_json,
    dump_lcms_settings_toml,
    dump_lcms_collection_settings_json,
    dump_lcms_collection_settings_toml,
)
from corems.encapsulation.constant import DEFAULT_HDF5_COMPRESSION
from corems.mass_spectrum.output.export import (
    HighResMassSpecExport,
    hdf5_dataset_kwargs,
)
from corems.molecular_formula.calc.MolecularFormulaCalc import MolecularFormulaCalc
from corems.molecular_formula.factory.MolecularFormulaFactory import MolecularFormula
from corems.molecular_id.calc.SpectralSimilarity import methods_name

# Canonical location is encapsulation.constant.ION_TYPE_DICT; re-export.
from corems.encapsulation.constant import ION_TYPE_DICT

ion_type_dict = ION_TYPE_DICT


class LowResGCMSExport:
    """A class to export low resolution GC-MS data.

    This class provides methods to export low resolution GC-MS data to various formats such as Excel, CSV, Parquet, HDF5, and Pandas DataFrame.

    Parameters:
    ----------
    out_file_path : str
        The output file path.
    gcms : object
        The low resolution GCMS object.

    Attributes:
    ----------
    output_file : Path
        The output file path as a Path object.
    gcms : object
        The low resolution GCMS object.

    Methods:
    -------
    * get_pandas_df(id_label="corems:"). Get the exported data as a Pandas DataFrame.
    * get_json(nan=False, id_label="corems:"). Get the exported data as a JSON string.
    * to_pandas(write_metadata=True, id_label="corems:"). Export the data to a Pandas DataFrame and save it as a pickle file.
    * to_excel(write_mode='a', write_metadata=True, id_label="corems:"),
        Export the data to an Excel file.
    * to_csv(separate_output=False, write_mode="w", write_metadata=True, id_label="corems:").
        Export the data to a CSV file.
    * to_parquet(write_metadata=True, id_label="corems:").
        Export the data to a Parquet file.
    * to_hdf(id_label="corems:").
        Export the data to an HDF5 file.
    * get_data_stats(gcms).
        Get statistics about the GCMS data.

    """

    def __init__(self, out_file_path, gcms):
        self.output_file = Path(out_file_path)

        self.gcms = gcms

        self._init_columns()

    def _init_columns(self):
        """Initialize the column names for the exported data.

        Returns:
        -------
        list
            The list of column names.
        """

        columns = [
            "Sample name",
            "Peak Index",
            "Retention Time",
            "Retention Time Ref",
            "Peak Height",
            "Peak Area",
            "Retention index",
            "Retention index Ref",
            "Retention Index Score",
            "Similarity Score",
            "Spectral Similarity Score",
            "Compound Name",
            "Chebi ID",
            "Kegg Compound ID",
            "Inchi",
            "Inchi Key",
            "Smiles",
            "Molecular Formula",
            "IUPAC Name",
            "Traditional Name",
            "Common Name",
            "Derivatization",
        ]

        if self.gcms.molecular_search_settings.exploratory_mode:
            columns.extend(
                [
                    "Weighted Cosine Correlation",
                    "Cosine Correlation",
                    "Stein Scott Similarity",
                    "Pearson Correlation",
                    "Spearman Correlation",
                    "Kendall Tau Correlation",
                    "Euclidean Distance",
                    "Manhattan Distance",
                    "Jaccard Distance",
                    "DWT Correlation",
                    "DFT Correlation",
                ]
            )

            columns.extend(list(methods_name.values()))

        return columns

    def get_pandas_df(self, id_label="corems:"):
        """Get the exported data as a Pandas DataFrame.

        Parameters:
        ----------
        id_label : str, optional
            The ID label for the data. Default is "corems:".

        Returns:
        -------
        DataFrame
            The exported data as a Pandas DataFrame.
        """

        columns = self._init_columns()

        dict_data_list = self.get_list_dict_data(self.gcms)

        df = DataFrame(dict_data_list, columns=columns)

        df.attrs["name"] = self.gcms.sample_name

        return df

    def get_json(self, nan=False, id_label="corems:"):
        """Get the exported data as a JSON string.

        Parameters:
        ----------
        nan : bool, optional
            Whether to include NaN values in the JSON string. Default is False.
        id_label : str, optional
            The ID label for the data. Default is "corems:".

        """

        import json

        dict_data_list = self.get_list_dict_data(self.gcms)

        return json.dumps(
            dict_data_list, sort_keys=False, indent=4, separators=(",", ": ")
        )

    def to_pandas(self, write_metadata=True, id_label="corems:"):
        """Export the data to a Pandas DataFrame and save it as a pickle file.

        Parameters:
        ----------
        write_metadata : bool, optional
            Whether to write metadata to the output file.
        id_label : str, optional
            The ID label for the data.
        """

        columns = self._init_columns()

        dict_data_list = self.get_list_dict_data(self.gcms)

        df = DataFrame(dict_data_list, columns=columns)

        df.to_pickle(self.output_file.with_suffix(".pkl"))

        if write_metadata:
            self.write_settings(
                self.output_file.with_suffix(".pkl"), self.gcms, id_label="corems:"
            )

    def to_excel(self, write_mode="a", write_metadata=True, id_label="corems:"):
        """Export the data to an Excel file.

        Parameters:
        ----------
        write_mode : str, optional
            The write mode for the Excel file. Default is 'a' (append).
        write_metadata : bool, optional
            Whether to write metadata to the output file. Default is True.
        id_label : str, optional
            The ID label for the data. Default is "corems:".
        """

        out_put_path = self.output_file.with_suffix(".xlsx")

        columns = self._init_columns()

        dict_data_list = self.get_list_dict_data(self.gcms)

        df = DataFrame(dict_data_list, columns=columns)

        if write_mode == "a" and out_put_path.exists():
            writer = ExcelWriter(out_put_path, engine="openpyxl")
            # try to open an existing workbook
            writer.book = load_workbook(out_put_path)
            # copy existing sheets
            writer.sheets = dict((ws.title, ws) for ws in writer.book.worksheets)
            # read existing file
            reader = read_excel(out_put_path)
            # write out the new sheet
            df.to_excel(writer, index=False, header=False, startrow=len(reader) + 1)

            writer.close()
        else:
            df.to_excel(
                self.output_file.with_suffix(".xlsx"), index=False, engine="openpyxl"
            )

        if write_metadata:
            self.write_settings(out_put_path, self.gcms, id_label=id_label)

    def to_csv(
        self,
        separate_output=False,
        write_mode="w",
        write_metadata=True,
        id_label="corems:",
    ):
        """Export the data to a CSV file.

        Parameters:
        ----------
        separate_output : bool, optional
            Whether to separate the output into multiple files. Default is False.
        write_mode : str, optional
            The write mode for the CSV file. Default is 'w' (write).
        write_metadata : bool, optional
            Whether to write metadata to the output file. Default is True.
        id_label : str, optional
            The ID label for the data. Default is "corems:".
        """

        if separate_output:
            # set write mode to write
            # this mode will overwrite the file without warning
            write_mode = "w"
        else:
            # set write mode to append
            write_mode = "a"

        columns = self._init_columns()

        dict_data_list = self.get_list_dict_data(self.gcms)

        out_put_path = self.output_file.with_suffix(".csv")

        write_header = not out_put_path.exists()

        try:
            with open(out_put_path, write_mode, newline="") as csvfile:
                writer = csv.DictWriter(csvfile, fieldnames=columns)
                if write_header:
                    writer.writeheader()
                for data in dict_data_list:
                    writer.writerow(data)

            if write_metadata:
                self.write_settings(out_put_path, self.gcms, id_label=id_label)

        except IOError as ioerror:
            print(ioerror)

    def to_parquet(self, write_metadata=True, id_label="corems:"):
        """Export the data to a Parquet file.

        Parameters:
        ----------
        write_metadata : bool, optional
            Whether to write metadata to the output file. Default is True.
        id_label : str, optional
            The ID label for the data. Default is "corems:".

        Notes
        -----
        Requires ``pyarrow`` (or ``fastparquet``) for pandas Parquet I/O.
        """

        columns = self._init_columns()

        dict_data_list = self.get_list_dict_data(self.gcms)

        df = DataFrame(dict_data_list, columns=columns)

        out_put_path = self.output_file.with_suffix(".parquet")
        df.to_parquet(out_put_path, index=False)

        if write_metadata:
            self.write_settings(out_put_path, self.gcms, id_label=id_label)

    def to_hdf(self, id_label="corems:"):
        """Export the data to an HDF5 file.

        Parameters:
        ----------
        id_label : str, optional
            The ID label for the data. Default is "corems:".
        """

        # save sample at a time
        def add_compound(gc_peak, compound_obj):
            modifier = compound_obj.classify if compound_obj.classify else ""
            compound_group = compound_obj.name.replace("/", "") + " " + modifier

            if compound_group not in peak_group:
                compound_group = peak_group.create_group(compound_group)

                # compound_group.attrs["retention_time"] = compound_obj.retention_time
                compound_group.attrs["retention_index"] = compound_obj.ri
                compound_group.attrs["retention_index_score"] = compound_obj.ri_score
                compound_group.attrs["spectral_similarity_score"] = (
                    compound_obj.spectral_similarity_score
                )
                compound_group.attrs["similarity_score"] = compound_obj.similarity_score

                compond_mz = compound_group.create_dataset(
                    "mz", data=np.array(compound_obj.mz), dtype="f8"
                )
                compond_abundance = compound_group.create_dataset(
                    "abundance", data=np.array(compound_obj.abundance), dtype="f8"
                )

                if self.gcms.molecular_search_settings.exploratory_mode:
                    compound_group.attrs["Spectral Similarities"] = json.dumps(
                        compound_obj.spectral_similarity_scores,
                        sort_keys=False,
                        indent=4,
                        separators=(",", ":"),
                    )
            else:
                warnings.warn("Skipping duplicate reference compound.")

        import json
        from datetime import datetime, timezone

        import h5py
        import numpy as np

        output_path = self.output_file.with_suffix(".hdf5")

        with h5py.File(output_path, "w") as hdf_handle:
            timenow = str(datetime.now(timezone.utc).strftime("%d/%m/%Y %H:%M:%S %Z"))
            hdf_handle.attrs["time_stamp"] = timenow
            hdf_handle.attrs["data_structure"] = "gcms"
            hdf_handle.attrs["analyzer"] = self.gcms.analyzer
            hdf_handle.attrs["instrument_label"] = self.gcms.instrument_label

            hdf_handle.attrs["sample_id"] = "self.gcms.id"
            hdf_handle.attrs["sample_name"] = self.gcms.sample_name
            hdf_handle.attrs["input_data"] = str(self.gcms.file_location)
            hdf_handle.attrs["output_data"] = str(output_path)
            hdf_handle.attrs["output_data_id"] = id_label + uuid.uuid4().hex
            hdf_handle.attrs["corems_version"] = __version__

            hdf_handle.attrs["Stats"] = json.dumps(
                self.get_data_stats(self.gcms),
                sort_keys=False,
                indent=4,
                separators=(",", ": "),
            )
            hdf_handle.attrs["Calibration"] = json.dumps(
                self.get_calibration_stats(self.gcms, id_label),
                sort_keys=False,
                indent=4,
                separators=(",", ": "),
            )
            hdf_handle.attrs["Blank"] = json.dumps(
                self.get_blank_stats(self.gcms),
                sort_keys=False,
                indent=4,
                separators=(",", ": "),
            )

            corems_dict_setting = parameter_to_dict.get_dict_data_gcms(self.gcms)
            hdf_handle.attrs["CoreMSParameters"] = json.dumps(
                corems_dict_setting, sort_keys=False, indent=4, separators=(",", ": ")
            )

            scans_dataset = hdf_handle.create_dataset(
                "scans", data=np.array(self.gcms.scans_number), dtype="f8"
            )
            rt_dataset = hdf_handle.create_dataset(
                "rt", data=np.array(self.gcms.retention_time), dtype="f8"
            )
            tic_dataset = hdf_handle.create_dataset(
                "tic", data=np.array(self.gcms.tic), dtype="f8"
            )
            processed_tic_dataset = hdf_handle.create_dataset(
                "processed_tic", data=np.array(self.gcms.processed_tic), dtype="f8"
            )

            output_score_method = (
                self.gcms.molecular_search_settings.output_score_method
            )

            for gc_peak in self.gcms:
                # print(gc_peak.retention_time)
                # print(gc_peak.tic)

                # check if there is a compound candidate
                peak_group = hdf_handle.create_group(str(gc_peak.retention_time))
                peak_group.attrs["deconvolution"] = int(
                    self.gcms.chromatogram_settings.use_deconvolution
                )

                peak_group.attrs["start_scan"] = gc_peak.start_scan
                peak_group.attrs["apex_scan"] = gc_peak.apex_scan
                peak_group.attrs["final_scan"] = gc_peak.final_scan

                peak_group.attrs["retention_index"] = gc_peak.ri
                peak_group.attrs["retention_time"] = gc_peak.retention_time
                peak_group.attrs["area"] = gc_peak.area

                mz = peak_group.create_dataset(
                    "mz", data=np.array(gc_peak.mass_spectrum.mz_exp), dtype="f8"
                )
                abundance = peak_group.create_dataset(
                    "abundance",
                    data=np.array(gc_peak.mass_spectrum.abundance),
                    dtype="f8",
                )

                if gc_peak:
                    if output_score_method == "highest_sim_score":
                        compound_obj = gc_peak.highest_score_compound
                        add_compound(gc_peak, compound_obj)

                    elif output_score_method == "highest_ss":
                        compound_obj = gc_peak.highest_ss_compound
                        add_compound(gc_peak, compound_obj)

                    else:
                        for compound_obj in gc_peak:
                            add_compound(gc_peak, compound_obj)

    def get_data_stats(self, gcms):
        """Get statistics about the GCMS data.

        Parameters:
        ----------
        gcms : object
            The low resolution GCMS object.

        Returns:
        -------
        dict
            A dictionary containing the data statistics.
        """

        matched_peaks = gcms.matched_peaks
        no_matched_peaks = gcms.no_matched_peaks
        unique_metabolites = gcms.unique_metabolites

        peak_matchs_above_0p85 = 0
        unique_peak_match_above_0p85 = 0
        for match_peak in matched_peaks:
            gc_peak_above_85 = 0
            matches_above_85 = list(
                filter(lambda m: m.similarity_score >= 0.85, match_peak)
            )
            if matches_above_85:
                peak_matchs_above_0p85 += 1
            if len(matches_above_85) == 1:
                unique_peak_match_above_0p85 += 1

        data_stats = {}
        data_stats["average_signal_noise"] = "ni"
        data_stats["chromatogram_dynamic_range"] = gcms.dynamic_range
        data_stats["total_number_peaks"] = len(gcms)
        data_stats["total_peaks_matched"] = len(matched_peaks)
        data_stats["total_peaks_without_matches"] = len(no_matched_peaks)
        data_stats["total_matches_above_similarity_score_0.85"] = peak_matchs_above_0p85
        data_stats["single_matches_above_similarity_score_0.85"] = (
            unique_peak_match_above_0p85
        )
        data_stats["unique_metabolites"] = len(unique_metabolites)

        return data_stats

    def get_calibration_stats(self, gcms, id_label):
        """Get statistics about the GC-MS calibration.

        Parameters:
        ----------
        """
        calibration_parameters = {}

        calibration_parameters["calibration_rt_ri_pairs_ref"] = gcms.ri_pairs_ref
        calibration_parameters["data_url"] = str(gcms.cal_file_path)
        calibration_parameters["has_input"] = id_label + corems_md5(gcms.cal_file_path)
        calibration_parameters["data_name"] = str(gcms.cal_file_path.stem)
        calibration_parameters["calibration_method"] = ""

        return calibration_parameters

    def get_blank_stats(self, gcms):
        """Get statistics about the GC-MS blank."""
        blank_parameters = {}

        blank_parameters["data_name"] = "ni"
        blank_parameters["blank_id"] = "ni"
        blank_parameters["data_url"] = "ni"
        blank_parameters["has_input"] = "ni"
        blank_parameters["common_features_to_blank"] = "ni"

        return blank_parameters

    def get_instrument_metadata(self, gcms):
        """Get metadata about the GC-MS instrument."""
        instrument_metadata = {}

        instrument_metadata["analyzer"] = gcms.analyzer
        instrument_metadata["instrument_label"] = gcms.instrument_label
        instrument_metadata["instrument_id"] = uuid.uuid4().hex

        return instrument_metadata

    def get_data_metadata(self, gcms, id_label, output_path):
        """Get metadata about the GC-MS data.

        Parameters:
        ----------
        gcms : object
            The low resolution GCMS object.
        id_label : str
            The ID label for the data.
        output_path : str
            The output file path.

        Returns:
        -------
        dict
            A dictionary containing the data metadata.
        """
        if isinstance(output_path, str):
            output_path = Path(output_path)

        paramaters_path = output_path.with_suffix(".json")

        if paramaters_path.exists():
            with paramaters_path.open() as current_param:
                metadata = json.load(current_param)
                data_metadata = metadata.get("Data")
        else:
            data_metadata = {}
            data_metadata["data_name"] = []
            data_metadata["input_data_url"] = []
            data_metadata["has_input"] = []

        data_metadata["data_name"].append(gcms.sample_name)
        data_metadata["input_data_url"].append(str(gcms.file_location))
        data_metadata["has_input"].append(id_label + corems_md5(gcms.file_location))

        data_metadata["output_data_name"] = str(output_path.stem)
        data_metadata["output_data_url"] = str(output_path)
        data_metadata["has_output"] = id_label + corems_md5(output_path)

        return data_metadata

    def get_parameters_json(self, gcms, id_label, output_path):
        """Get the parameters as a JSON string.

        Parameters:
        ----------
        gcms : GCMS object
            The low resolution GCMS object.
        id_label : str
            The ID label for the data.
        output_path : str
            The output file path.

        Returns:
        -------
        str
            The parameters as a JSON string.
        """

        output_parameters_dict = {}
        output_parameters_dict["Data"] = self.get_data_metadata(
            gcms, id_label, output_path
        )
        output_parameters_dict["Stats"] = self.get_data_stats(gcms)
        output_parameters_dict["Calibration"] = self.get_calibration_stats(
            gcms, id_label
        )
        output_parameters_dict["Blank"] = self.get_blank_stats(gcms)
        output_parameters_dict["Instrument"] = self.get_instrument_metadata(gcms)
        corems_dict_setting = parameter_to_dict.get_dict_data_gcms(gcms)
        corems_dict_setting["corems_version"] = __version__
        output_parameters_dict["CoreMSParameters"] = corems_dict_setting
        output_parameters_dict["has_metabolite"] = gcms.metabolites_data
        output = json.dumps(
            output_parameters_dict, sort_keys=False, indent=4, separators=(",", ": ")
        )

        return output

    def write_settings(self, output_path, gcms, id_label="emsl:"):
        """Write the settings to a JSON file.

        Parameters:
        ----------
        output_path : str
            The output file path.
        gcms : GCMS object
            The low resolution GCMS object.
        id_label : str
            The ID label for the data. Default is "emsl:".

        """

        output = self.get_parameters_json(gcms, id_label, output_path)

        with open(
            output_path.with_suffix(".json"),
            "w",
            encoding="utf8",
        ) as outfile:
            outfile.write(output)

    def get_list_dict_data(self, gcms, include_no_match=True, no_match_inline=False):
        """Get the exported data as a list of dictionaries.

        Parameters:
        ----------
        gcms : object
            The low resolution GCMS object.
        include_no_match : bool, optional
            Whether to include no match data. Default is True.
        no_match_inline : bool, optional
            Whether to include no match data inline. Default is False.

        Returns:
        -------
        list
            The exported data as a list of dictionaries.
        """

        output_score_method = gcms.molecular_search_settings.output_score_method

        dict_data_list = []

        def add_match_dict_data():
            derivatization = "{}:{}:{}".format(
                compound_obj.classify,
                compound_obj.derivativenum,
                compound_obj.derivatization,
            )
            out_dict = {
                "Sample name": gcms.sample_name,
                "Peak Index": gcpeak_index,
                "Retention Time": gc_peak.retention_time,
                "Retention Time Ref": compound_obj.retention_time,
                "Peak Height": gc_peak.tic,
                "Peak Area": gc_peak.area,
                "Retention index": gc_peak.ri,
                "Retention index Ref": compound_obj.ri,
                "Retention Index Score": compound_obj.ri_score,
                "Spectral Similarity Score": compound_obj.spectral_similarity_score,
                "Similarity Score": compound_obj.similarity_score,
                "Compound Name": compound_obj.name,
                "Chebi ID": compound_obj.metadata.chebi,
                "Kegg Compound ID": compound_obj.metadata.kegg,
                "Inchi": compound_obj.metadata.inchi,
                "Inchi Key": compound_obj.metadata.inchikey,
                "Smiles": compound_obj.metadata.smiles,
                "Molecular Formula": compound_obj.formula,
                "IUPAC Name": compound_obj.metadata.iupac_name,
                "Traditional Name": compound_obj.metadata.traditional_name,
                "Common Name": compound_obj.metadata.common_name,
                "Derivatization": derivatization,
            }

            if self.gcms.molecular_search_settings.exploratory_mode:
                out_dict.update(
                    {
                        "Weighted Cosine Correlation": compound_obj.spectral_similarity_scores.get(
                            "weighted_cosine_correlation"
                        ),
                        "Cosine Correlation": compound_obj.spectral_similarity_scores.get(
                            "cosine_correlation"
                        ),
                        "Stein Scott Similarity": compound_obj.spectral_similarity_scores.get(
                            "stein_scott_similarity"
                        ),
                        "Pearson Correlation": compound_obj.spectral_similarity_scores.get(
                            "pearson_correlation"
                        ),
                        "Spearman Correlation": compound_obj.spectral_similarity_scores.get(
                            "spearman_correlation"
                        ),
                        "Kendall Tau Correlation": compound_obj.spectral_similarity_scores.get(
                            "kendall_tau_correlation"
                        ),
                        "DFT Correlation": compound_obj.spectral_similarity_scores.get(
                            "dft_correlation"
                        ),
                        "DWT Correlation": compound_obj.spectral_similarity_scores.get(
                            "dwt_correlation"
                        ),
                        "Euclidean Distance": compound_obj.spectral_similarity_scores.get(
                            "euclidean_distance"
                        ),
                        "Manhattan Distance": compound_obj.spectral_similarity_scores.get(
                            "manhattan_distance"
                        ),
                        "Jaccard Distance": compound_obj.spectral_similarity_scores.get(
                            "jaccard_distance"
                        ),
                    }
                )
                for method in methods_name:
                    out_dict[methods_name.get(method)] = (
                        compound_obj.spectral_similarity_scores.get(method)
                    )

            dict_data_list.append(out_dict)

        def add_no_match_dict_data():
            dict_data_list.append(
                {
                    "Sample name": gcms.sample_name,
                    "Peak Index": gcpeak_index,
                    "Retention Time": gc_peak.retention_time,
                    "Peak Height": gc_peak.tic,
                    "Peak Area": gc_peak.area,
                    "Retention index": gc_peak.ri,
                }
            )

        for gcpeak_index, gc_peak in enumerate(gcms.sorted_gcpeaks):
            # check if there is a compound candidate
            if gc_peak:
                if output_score_method == "highest_sim_score":
                    compound_obj = gc_peak.highest_score_compound
                    add_match_dict_data()

                elif output_score_method == "highest_ss":
                    compound_obj = gc_peak.highest_ss_compound
                    add_match_dict_data()

                else:
                    for compound_obj in gc_peak:
                        add_match_dict_data()  # add monoisotopic peak

            else:
                # include not_match
                if include_no_match and no_match_inline:
                    add_no_match_dict_data()

        if include_no_match and not no_match_inline:
            for gcpeak_index, gc_peak in enumerate(gcms.sorted_gcpeaks):
                if not gc_peak:
                    add_no_match_dict_data()

        return dict_data_list


class HighResMassSpectraExport(HighResMassSpecExport):
    """A class to export high resolution mass spectra data.

    This class provides methods to export high resolution mass spectra data to various formats
    such as Excel, CSV, Parquet, HDF5, and Pandas DataFrame.

    Parameters
    ----------
    out_file_path : str | Path
        The output file path.
    mass_spectra : object
        The high resolution mass spectra object.
    output_type : str, optional
        The output type. Default is 'excel'.

    Attributes
    ----------
    output_file : Path
        The output file path without suffix
    dir_loc : Path
        The directory location for the output file,
        by default this will be the output_file + ".corems" and all output files will be
        written into this location
    mass_spectra : MassSpectraBase
        The high resolution mass spectra object.
    """

    def __init__(self, out_file_path, mass_spectra, output_type="excel"):
        super().__init__(
            out_file_path=out_file_path, mass_spectrum=None, output_type=output_type
        )

        self.dir_loc = Path(out_file_path + ".corems")
        self.dir_loc.mkdir(parents=True, exist_ok=True)
        # Place the output file in the directory
        self.output_file = self.dir_loc / Path(out_file_path).name
        self._output_type = output_type  # 'excel', 'csv', 'pandas', 'parquet' or 'hdf5'
        self.mass_spectra = mass_spectra
        self.atoms_order_list = None
        self._init_columns()

    def get_pandas_df(self):
        """Get the mass spectra as a list of Pandas DataFrames."""

        list_df = []

        for mass_spectrum in self.mass_spectra:
            columns = self.columns_label + self.get_all_used_atoms_in_order(
                mass_spectrum
            )

            dict_data_list = self.get_list_dict_data(mass_spectrum)

            df = DataFrame(dict_data_list, columns=columns)

            scan_number = mass_spectrum.scan_number

            df.attrs["name"] = str(self.output_file) + "_" + str(scan_number)

            list_df.append(df)

        return list_df

    def to_pandas(self, write_metadata=True):
        """Export the data to a Pandas DataFrame and save it as a pickle file.

        Parameters:
        ----------
        write_metadata : bool, optional
            Whether to write metadata to the output file. Default is True.
        """

        for mass_spectrum in self.mass_spectra:
            columns = self.columns_label + self.get_all_used_atoms_in_order(
                mass_spectrum
            )

            dict_data_list = self.get_list_dict_data(mass_spectrum)

            df = DataFrame(dict_data_list, columns=columns)

            scan_number = mass_spectrum.scan_number

            out_filename = Path(
                "%s_scan%s%s" % (self.output_file, str(scan_number), ".pkl")
            )

            df.to_pickle(self.dir_loc / out_filename)

            if write_metadata:
                self.write_settings(
                    self.dir_loc / out_filename.with_suffix(""), mass_spectrum
                )

    def to_excel(self, write_metadata=True):
        """Export the data to an Excel file.

        Parameters:
        ----------
        write_metadata : bool, optional
            Whether to write metadata to the output file. Default is True.
        """
        for mass_spectrum in self.mass_spectra:
            columns = self.columns_label + self.get_all_used_atoms_in_order(
                mass_spectrum
            )

            dict_data_list = self.get_list_dict_data(mass_spectrum)

            df = DataFrame(dict_data_list, columns=columns)

            scan_number = mass_spectrum.scan_number

            out_filename = Path(
                "%s_scan%s%s" % (self.output_file, str(scan_number), ".xlsx")
            )

            df.to_excel(self.dir_loc / out_filename)

            if write_metadata:
                self.write_settings(
                    self.dir_loc / out_filename.with_suffix(""), mass_spectrum
                )

    def to_csv(self, write_metadata=True):
        """Export the data to a CSV file.

        Parameters:
        ----------
        write_metadata : bool, optional
            Whether to write metadata to the output file. Default is True.
        """
        import csv

        for mass_spectrum in self.mass_spectra:
            columns = self.columns_label + self.get_all_used_atoms_in_order(
                mass_spectrum
            )

            scan_number = mass_spectrum.scan_number

            dict_data_list = self.get_list_dict_data(mass_spectrum)

            out_filename = Path(
                "%s_scan%s%s" % (self.output_file, str(scan_number), ".csv")
            )

            with open(self.dir_loc / out_filename, "w", newline="") as csvfile:
                writer = csv.DictWriter(csvfile, fieldnames=columns)
                writer.writeheader()
                for data in dict_data_list:
                    writer.writerow(data)

            if write_metadata:
                self.write_settings(
                    self.dir_loc / out_filename.with_suffix(""), mass_spectrum
                )

    def to_parquet(self, write_metadata=True):
        """Export the data to a Parquet file.

        Parameters:
        ----------
        write_metadata : bool, optional
            Whether to write metadata to the output file. Default is True.

        Notes
        -----
        Requires ``pyarrow`` (or ``fastparquet``) for pandas Parquet I/O.
        """
        for mass_spectrum in self.mass_spectra:
            columns = self.columns_label + self.get_all_used_atoms_in_order(
                mass_spectrum
            )

            dict_data_list = self.get_list_dict_data(mass_spectrum)

            df = DataFrame(dict_data_list, columns=columns)

            scan_number = mass_spectrum.scan_number

            out_filename = Path(
                "%s_scan%s%s" % (self.output_file, str(scan_number), ".parquet")
            )

            df.to_parquet(self.dir_loc / out_filename, index=False)

            if write_metadata:
                self.write_settings(
                    self.dir_loc / out_filename.with_suffix(""), mass_spectrum
                )

    def get_mass_spectra_attrs(self):
        """Get the mass spectra attributes as a JSON string.

        Parameters:
        ----------
        mass_spectra : object
            The high resolution mass spectra object.

        Returns:
        -------
        str
            The mass spectra attributes as a JSON string.
        """
        dict_ms_attrs = {}
        dict_ms_attrs["analyzer"] = self.mass_spectra.analyzer
        dict_ms_attrs["instrument_label"] = self.mass_spectra.instrument_label
        dict_ms_attrs["sample_name"] = self.mass_spectra.sample_name

        return json.dumps(
            dict_ms_attrs, sort_keys=False, indent=4, separators=(",", ": ")
        )

    def to_hdf(
        self,
        overwrite=False,
        export_raw=True,
        compression=DEFAULT_HDF5_COMPRESSION,
        profile_dtype="f4",
    ):
        """Export the data to an HDF5 file.

        Parameters
        ----------
        overwrite : bool, optional
            Whether to overwrite the output file. Default is False.
        export_raw : bool, optional
            Whether to export the raw mass spectra data. Default is True.
        compression : int, str or None, optional
            Compression for the written datasets: a gzip level 0-9,
            ``"lzf"``, or ``None``/``"none"``. Default is 4. ``"lzf"`` is
            h5py's own filter, not a standard HDF5 one -- it needs h5py (or
            a tool with the lzf plugin) to read the result back.
        profile_dtype : str, optional
            dtype used for the stored profile m/z/abundance arrays
            (``"f4"`` or ``"f8"``). Default is ``"f4"``.
        """
        if overwrite:
            if self.output_file.with_suffix(".hdf5").exists():
                self.output_file.with_suffix(".hdf5").unlink()

        with h5py.File(self.output_file.with_suffix(".hdf5"), "a") as hdf_handle:
            if not hdf_handle.attrs.get("date_utc"):
                # Set metadata for all mass spectra
                timenow = str(
                    datetime.now(timezone.utc).strftime("%d/%m/%Y %H:%M:%S %Z")
                )
                hdf_handle.attrs["date_utc"] = timenow
                hdf_handle.attrs["filename"] = self.mass_spectra.file_location.name
                hdf_handle.attrs["data_structure"] = "mass_spectra"
                hdf_handle.attrs["analyzer"] = self.mass_spectra.analyzer
                hdf_handle.attrs["instrument_label"] = (
                    self.mass_spectra.instrument_label
                )
                hdf_handle.attrs["sample_name"] = self.mass_spectra.sample_name
                hdf_handle.attrs["polarity"] = self.mass_spectra.polarity
                hdf_handle.attrs["parser_type"] = (
                    self.mass_spectra.spectra_parser_class.__name__
                )
                hdf_handle.attrs["original_file_location"] = (
                    self.mass_spectra.file_location._str
                )

                # Save creation time from the cached parser when one is configured.
                try:
                    if (
                        getattr(self.mass_spectra, "spectra_parser_class", None)
                        is not None
                    ):
                        parser = self.mass_spectra.spectra_parser
                        if parser is not None and hasattr(parser, "get_creation_time"):
                            creation_time = parser.get_creation_time()
                            if creation_time is not None:
                                hdf_handle.attrs["creation_time"] = (
                                    creation_time.isoformat()
                                )
                except Exception:
                    pass  # If creation time cannot be retrieved, skip it

            if "mass_spectra" not in hdf_handle:
                mass_spectra_group = hdf_handle.create_group("mass_spectra")
            else:
                mass_spectra_group = hdf_handle.get("mass_spectra")

            for mass_spectrum in self.mass_spectra:
                group_key = str(int(mass_spectrum.scan_number))

                self.add_mass_spectrum_to_hdf5(
                    hdf_handle,
                    mass_spectrum,
                    group_key,
                    mass_spectra_group,
                    export_raw,
                    compression=compression,
                    profile_dtype=profile_dtype,
                )


class LCMSExport(HighResMassSpectraExport):
    """A class to export high resolution LC-MS data.

    This class provides methods to export high resolution LC-MS data to HDF5
    and Parquet (tabular datasets that mirror the main HDF5 groups).

    Parameters
    ----------
    out_file_path : str | Path
        The output file path, do not include the file extension.
    lcms_object : LCMSBase
        The high resolution lc-ms object.
    """

    def __init__(self, out_file_path, mass_spectra):
        super().__init__(out_file_path, mass_spectra, output_type="hdf5")

    @staticmethod
    def _prepare_df_for_parquet(df):
        """Make a DataFrame Parquet-safe by normalizing nested/mixed object values.

        Parameters
        ----------
        df : DataFrame
            Input dataframe.

        Returns
        -------
        DataFrame
            Copy suitable for ``DataFrame.to_parquet``.

        Notes
        -----
        Object columns with mixed Python types (especially ``bool`` mixed with
        ``int``) fail under pyarrow. Nested containers are JSON-serialized;
        mixed scalar object columns are coerced to a single type or strings.
        """
        if df is None or df.empty:
            return df

        out = df.copy()
        out.columns = [str(c) for c in out.columns]

        for col in out.columns:
            series = out[col]
            if series.dtype != object:
                continue

            def _normalize(value):
                if value is None:
                    return None
                try:
                    # Avoid treating array-likes as NA; only scalar NA checks
                    if not isinstance(
                        value, (list, tuple, dict, np.ndarray)
                    ) and pd.isna(value):
                        return None
                except (TypeError, ValueError):
                    pass
                if isinstance(value, (list, tuple, dict)):
                    return json.dumps(value)
                if isinstance(value, np.ndarray):
                    return json.dumps(value.tolist())
                if isinstance(value, (bool, np.bool_)):
                    return bool(value)
                if isinstance(value, (np.integer,)):
                    return int(value)
                if isinstance(value, (np.floating,)):
                    return float(value)
                return value

            normalized = series.map(_normalize)
            non_null = [v for v in normalized.tolist() if v is not None]

            has_bool = any(isinstance(v, bool) for v in non_null)
            # bool is a subclass of int; exclude bools from int detection
            has_int = any(
                isinstance(v, int) and not isinstance(v, bool) for v in non_null
            )
            has_float = any(isinstance(v, float) for v in non_null)
            has_str = any(isinstance(v, str) for v in non_null)
            has_other = any(
                not isinstance(v, (bool, int, float, str)) for v in non_null
            )

            if (
                has_other
                or (has_str and (has_bool or has_int or has_float))
                or (has_bool and has_int)
            ):
                out[col] = normalized.map(lambda v: None if v is None else str(v))
            elif has_bool and not has_float:
                out[col] = normalized.map(
                    lambda v: None if v is None else bool(v)
                ).astype("boolean")
            elif has_float or has_int:
                out[col] = pd.to_numeric(pd.Series(normalized), errors="coerce")
            else:
                out[col] = normalized.map(lambda v: None if v is None else str(v))

        return out

    def _write_parquet(self, df, filename, overwrite=False):
        """Write a dataframe to a Parquet file under the export directory.

        Parameters
        ----------
        df : DataFrame
            Data to write.
        filename : str
            File name (with or without ``.parquet`` suffix).
        overwrite : bool, optional
            Whether to replace an existing file. Default is False.

        Returns
        -------
        Path or None
            Output path if written, otherwise None.
        """
        if df is None or df.empty:
            return None

        out_path = self.dir_loc / Path(filename).with_suffix(".parquet")
        if out_path.exists() and not overwrite:
            return out_path

        self._prepare_df_for_parquet(df).to_parquet(out_path, index=False)
        return out_path

    def _mass_spectra_to_parquet_df(self):
        """Build a single DataFrame of peak tables for all loaded mass spectra."""
        frames = []
        for mass_spectrum in self.mass_spectra:
            if mass_spectrum is None:
                continue
            columns = self.columns_label + self.get_all_used_atoms_in_order(
                mass_spectrum
            )
            dict_data_list = self.get_list_dict_data(mass_spectrum)
            df = DataFrame(dict_data_list, columns=columns)
            if df.empty:
                continue
            df.insert(0, "scan_number", mass_spectrum.scan_number)
            if getattr(mass_spectrum, "retention_time", None) is not None:
                df.insert(1, "retention_time", mass_spectrum.retention_time)
            frames.append(df)

        if not frames:
            return DataFrame()
        return pd.concat(frames, ignore_index=True)

    @staticmethod
    def _sequence_len(value):
        """Return length of a sequence/array, or 0 for None/empty/scalar-missing."""
        if value is None:
            return 0
        try:
            return len(value)
        except TypeError:
            return 0

    def _eics_to_parquet_df(self):
        """Build a long-format DataFrame of EIC time series."""
        frames = []
        for mz, eic_data in self.mass_spectra.eics.items():
            if eic_data is None:
                continue
            # Avoid `array or []` — numpy arrays are ambiguous in boolean context
            time = getattr(eic_data, "time", None)
            n = self._sequence_len(time)
            if n == 0:
                continue

            scans = getattr(eic_data, "scans", None)
            eic = getattr(eic_data, "eic", None)
            eic_smoothed = getattr(eic_data, "eic_smoothed", None)

            frame = {
                "mz": [mz] * n,
                "scans": list(scans) if self._sequence_len(scans) == n else [None] * n,
                "time": list(time),
                "eic": list(eic) if self._sequence_len(eic) == n else [None] * n,
            }
            if self._sequence_len(eic_smoothed) == n:
                frame["eic_smoothed"] = list(eic_smoothed)
            frames.append(DataFrame(frame))

        if not frames:
            return DataFrame()
        return pd.concat(frames, ignore_index=True)

    def _spectral_search_results_to_parquet_df(self):
        """Flatten spectral search results into a single DataFrame."""
        frames = []
        for scan_id, by_precursor in self.mass_spectra.spectral_search_results.items():
            for precursor_key, result in by_precursor.items():
                try:
                    df = result.to_dataframe()
                except Exception:
                    continue
                if df is None or df.empty:
                    continue
                df = df.copy()
                # to_dataframe() already includes these fields from the result object;
                # only set them when missing so we do not insert duplicate columns.
                if "query_spectrum_id" not in df.columns:
                    df.insert(
                        0,
                        "query_spectrum_id",
                        getattr(result, "query_spectrum_id", scan_id),
                    )
                if "precursor_mz" not in df.columns:
                    loc = 1 if "query_spectrum_id" in df.columns else 0
                    df.insert(
                        loc,
                        "precursor_mz",
                        getattr(result, "precursor_mz", precursor_key),
                    )
                frames.append(df)

        if not frames:
            return DataFrame()
        return pd.concat(frames, ignore_index=True)

    def to_parquet(
        self,
        overwrite=False,
        save_parameters=True,
        parameter_format="toml",
        export_spectra=True,
    ):
        """Export LC-MS datasets to Parquet files (tabular mirror of ``to_hdf``).

        Writes under ``{out_file_path}.corems/``:

        - ``scan_info.parquet``
        - ``mass_features.parquet``
        - ``induced_mass_features.parquet`` (if present)
        - ``mass_spectra.parquet`` (optional; all peak tables with scan metadata)
        - ``eics.parquet`` (if EICs are present and export is enabled)
        - ``spectral_search_results.parquet`` (if search results are present)
        - parameters as JSON or TOML when ``save_parameters`` is True

        Parameters
        ----------
        overwrite : bool, optional
            Whether to overwrite existing Parquet files. Default is False.
        save_parameters : bool, optional
            Whether to save processing parameters. Default is True.
        parameter_format : str, optional
            Parameter file format, ``'json'`` or ``'toml'``. Default is ``'toml'``.
        export_spectra : bool, optional
            Whether to export loaded mass-spectrum peak tables. Default is True.

        Notes
        -----
        Requires ``pyarrow`` (or ``fastparquet``) for pandas Parquet I/O.
        Raw profile arrays and nested HDF5-only blobs are not reproduced in full;
        use ``to_hdf`` for a complete self-contained archive.
        """
        self.dir_loc.mkdir(parents=True, exist_ok=True)

        # Scan metadata (same source as the HDF5 scan_info group)
        scan_df = self.mass_spectra.scan_df
        if scan_df is not None and not scan_df.empty:
            self._write_parquet(
                scan_df.reset_index(drop=True), "scan_info", overwrite=overwrite
            )

        # Mass features
        if len(self.mass_spectra.mass_features) > 0:
            mf_df = self.mass_spectra.mass_features_to_df().reset_index(drop=False)
            self._write_parquet(mf_df, "mass_features", overwrite=overwrite)

        if len(getattr(self.mass_spectra, "induced_mass_features", {}) or {}) > 0:
            imf_df = self.mass_spectra.mass_features_to_df(
                induced_features=True
            ).reset_index(drop=False)
            self._write_parquet(imf_df, "induced_mass_features", overwrite=overwrite)

        # Peak tables for loaded spectra
        if export_spectra:
            spectra_df = self._mass_spectra_to_parquet_df()
            self._write_parquet(spectra_df, "mass_spectra", overwrite=overwrite)

        # EICs
        export_eics = self.mass_spectra.parameters.lc_ms.export_eics
        if export_eics and len(self.mass_spectra.eics) > 0:
            eic_df = self._eics_to_parquet_df()
            self._write_parquet(eic_df, "eics", overwrite=overwrite)

        # Spectral search results
        if len(self.mass_spectra.spectral_search_results) > 0:
            search_df = self._spectral_search_results_to_parquet_df()
            self._write_parquet(
                search_df, "spectral_search_results", overwrite=overwrite
            )

        if save_parameters:
            if parameter_format not in ["json", "toml"]:
                raise ValueError("parameter_format must be 'json' or 'toml'")
            if parameter_format == "json":
                dump_lcms_settings_json(
                    filename=self.output_file.with_suffix(".json"),
                    lcms_obj=self.mass_spectra,
                )
            elif parameter_format == "toml":
                dump_lcms_settings_toml(
                    filename=self.output_file.with_suffix(".toml"),
                    lcms_obj=self.mass_spectra,
                )

    @staticmethod
    def _save_mass_features_dict_to_hdf5(
        mass_features_dict,
        mass_features_group,
        overwrite=False,
        compression=DEFAULT_HDF5_COMPRESSION,
    ):
        """Save a dictionary of mass features to an HDF5 group.

        This is a helper method that can be reused by different export classes.

        Parameters
        ----------
        mass_features_dict : dict
            Dictionary of mass features to save, keyed by mass feature ID.
        mass_features_group : h5py.Group
            The HDF5 group to save the mass features to.
        overwrite : bool, optional
            Whether to overwrite existing mass features. Default is False.
        compression : int, str or None, optional
            Compression for the written datasets: a gzip level 0-9,
            ``"lzf"``, or ``None``/``"none"``. Default is 4. ``"lzf"`` is
            h5py's own filter, not a standard HDF5 one -- it needs h5py (or
            a tool with the lzf plugin) to read the result back.
        """

        # Create group for each mass feature, with key as the mass feature id
        for k, v in mass_features_dict.items():
            if str(k) not in mass_features_group or overwrite:
                if str(k) in mass_features_group and overwrite:
                    del mass_features_group[str(k)]
                mass_features_group.create_group(str(k))
                # Loop through each of the mass feature attributes and add them as attributes (if single value) or datasets (if array)
                for k2, v2 in v.__dict__.items():
                    if v2 is not None:
                        # Check if the attribute is an integer or float and set as an attribute in the mass feature group
                        if k2 not in [
                            "chromatogram_parent",
                            "ms2_mass_spectra",
                            "mass_spectrum",
                            "_eic_data",
                            "ms2_similarity_results",
                        ]:
                            if k2 == "ms2_scan_numbers":
                                array = np.array(v2)
                                # Convert int64 to int32
                                if array.dtype == np.int64:
                                    array = array.astype(np.int32)
                                mass_features_group[str(k)].create_dataset(
                                    str(k2),
                                    data=array,
                                    **hdf5_dataset_kwargs(
                                        array.shape, compression=compression
                                    ),
                                )
                            elif k2 == "_half_height_width":
                                array = np.array(v2)
                                # Convert float64 to float32
                                if array.dtype == np.float64:
                                    array = array.astype(np.float32)
                                mass_features_group[str(k)].create_dataset(
                                    str(k2),
                                    data=array,
                                    **hdf5_dataset_kwargs(
                                        array.shape, compression=compression
                                    ),
                                )
                            elif k2 == "_ms_deconvoluted_idx":
                                array = np.array(v2)
                                # Convert int64 to int32
                                if array.dtype == np.int64:
                                    array = array.astype(np.int32)
                                mass_features_group[str(k)].create_dataset(
                                    str(k2),
                                    data=array,
                                    **hdf5_dataset_kwargs(
                                        array.shape, compression=compression
                                    ),
                                )
                            elif k2 == "associated_mass_features_deconvoluted":
                                array = np.array(v2)
                                # Convert int64 to int32
                                if array.dtype == np.int64:
                                    array = array.astype(np.int32)
                                mass_features_group[str(k)].create_dataset(
                                    str(k2),
                                    data=array,
                                    **hdf5_dataset_kwargs(
                                        array.shape, compression=compression
                                    ),
                                )
                            elif k2 == "_noise_score":
                                array = np.array(v2)
                                # Convert float64 to float32
                                if array.dtype == np.float64:
                                    array = array.astype(np.float32)
                                mass_features_group[str(k)].create_dataset(
                                    str(k2),
                                    data=array,
                                    **hdf5_dataset_kwargs(
                                        array.shape, compression=compression
                                    ),
                                )
                            elif (
                                isinstance(v2, int)
                                or isinstance(v2, float)
                                or isinstance(v2, str)
                                or isinstance(v2, np.integer)
                                or isinstance(v2, np.float32)
                                or isinstance(v2, np.float64)
                                or isinstance(v2, np.bool_)
                            ):
                                # Convert numpy types to smaller precision for storage
                                if isinstance(v2, np.int64):
                                    v2 = np.int32(v2)
                                elif isinstance(v2, np.float64):
                                    v2 = np.float32(v2)
                                mass_features_group[str(k)].attrs[str(k2)] = v2

    @staticmethod
    def _save_eics_dict_to_hdf5(
        eics_dict, eics_group, overwrite=False, compression=DEFAULT_HDF5_COMPRESSION
    ):
        """Save a dictionary of EICs to an HDF5 group.

        This is a static helper method that can be reused by different export classes
        to save EIC data in a consistent format.

        Parameters
        ----------
        eics_dict : dict
            Dictionary of EIC_Data objects, keyed by m/z value.
        eics_group : h5py.Group
            The HDF5 group to save the EICs to.
        overwrite : bool, optional
            Whether to overwrite existing EICs. Default is False.
        compression : int, str or None, optional
            Compression for the written datasets: a gzip level 0-9,
            ``"lzf"``, or ``None``/``"none"``. Default is 4. ``"lzf"`` is
            h5py's own filter, not a standard HDF5 one -- it needs h5py (or
            a tool with the lzf plugin) to read the result back.
        """
        for mz, eic_data in eics_dict.items():
            mz_str = str(mz)
            if mz_str not in eics_group or overwrite:
                if mz_str in eics_group and overwrite:
                    del eics_group[mz_str]
                eic_grp = eics_group.create_group(mz_str)
                eic_grp.attrs["mz"] = mz

                # Save all EIC_Data attributes as datasets
                for attr_name, attr_value in eic_data.__dict__.items():
                    if attr_value is not None:
                        array = np.array(attr_value)
                        # Apply data type optimization and compression
                        if array.dtype == np.int64:
                            array = array.astype(np.int32)
                        elif array.dtype == np.float64:
                            array = array.astype(np.float32)
                        elif array.dtype.str[0:2] == "<U":
                            # Convert Unicode strings to UTF-8 encoded strings
                            string_data = [str(item) for item in array]
                            string_dtype = h5py.string_dtype(encoding="utf-8")
                            eic_grp.create_dataset(
                                str(attr_name),
                                data=string_data,
                                dtype=string_dtype,
                                **hdf5_dataset_kwargs(
                                    array.shape, compression=compression, vlen_str=True
                                ),
                            )
                            continue
                        eic_grp.create_dataset(
                            str(attr_name),
                            data=array,
                            **hdf5_dataset_kwargs(array.shape, compression=compression),
                        )

    def _save_mass_features_to_hdf5(
        self,
        hdf_handle,
        group_name="mass_features",
        overwrite=False,
        compression=DEFAULT_HDF5_COMPRESSION,
    ):
        """Save the mass features to the HDF5 file.

        Parameters
        ----------
        hdf_handle : h5py.File
            The HDF5 file handle.
        group_name : str, optional
            The name of the group to save the mass features to. Default is 'mass_features'.
        overwrite : bool, optional
            Whether to overwrite the group if it exists. Default is False.
        compression : int, str or None, optional
            Compression for the written datasets: a gzip level 0-9,
            ``"lzf"``, or ``None``/``"none"``. Default is 4. ``"lzf"`` is
            h5py's own filter, not a standard HDF5 one -- it needs h5py (or
            a tool with the lzf plugin) to read the result back.
        """
        # Determine which mass features to save based on group_name
        if group_name == "induced_mass_features":
            if len(self.mass_spectra.induced_mass_features) == 0:
                return  # No induced mass features to save
            mass_features_dict = self.mass_spectra.induced_mass_features
        else:
            if len(self.mass_spectra.mass_features) == 0:
                return  # No mass features to save
            mass_features_dict = self.mass_spectra.mass_features

        # Add LCMS mass features to hdf5 file
        if group_name not in hdf_handle:
            mass_features_group = hdf_handle.create_group(group_name)
        else:
            mass_features_group = hdf_handle.get(group_name)

        # Use the static helper method to save the mass features
        self._save_mass_features_dict_to_hdf5(
            mass_features_dict, mass_features_group, overwrite, compression=compression
        )

    def to_hdf(
        self,
        overwrite=False,
        save_parameters=True,
        parameter_format="toml",
        compression=DEFAULT_HDF5_COMPRESSION,
        profile_dtype="f4",
    ):
        """Export the data to an HDF5.

        Parameters
        ----------
        overwrite : bool, optional
            Whether to overwrite the output file. Default is False.
        save_parameters : bool, optional
            Whether to save the parameters as a separate json or toml file. Default is True.
        parameter_format : str, optional
            The format to save the parameters in. Default is 'toml'.
        compression : int, str or None, optional
            Compression for the written datasets: a gzip level 0-9,
            ``"lzf"``, or ``None``/``"none"``. Default is 4. ``"lzf"`` is
            h5py's own filter, not a standard HDF5 one -- it needs h5py (or
            a tool with the lzf plugin) to read the result back.
        profile_dtype : str, optional
            dtype used for the stored profile m/z and abundance arrays
            (``"f4"`` or ``"f8"``). Default is ``"f4"``.

        Raises
        ------
        ValueError
            If parameter_format is not 'json' or 'toml'.
        """
        export_profile_spectra = (
            self.mass_spectra.parameters.lc_ms.export_profile_spectra
        )

        # Write the mass spectra data to the hdf5 file
        super().to_hdf(
            overwrite=overwrite,
            export_raw=export_profile_spectra,
            compression=compression,
            profile_dtype=profile_dtype,
        )

        # Write scan info, ms_unprocessed, mass features, eics, and ms2_search results to the hdf5 file
        with h5py.File(self.output_file.with_suffix(".hdf5"), "a") as hdf_handle:
            # Add scan_info to hdf5 file
            if "scan_info" not in hdf_handle or overwrite:
                if "scan_info" in hdf_handle and overwrite:
                    del hdf_handle["scan_info"]
                scan_info_group = hdf_handle.create_group("scan_info")
                for k, v in self.mass_spectra._scan_info.items():
                    array = np.array(list(v.values()))
                    if array.dtype.str[0:2] == "<U":
                        array = array.astype("S")
                    scan_info_group.create_dataset(
                        k,
                        data=array,
                        **hdf5_dataset_kwargs(array.shape, compression=compression),
                    )

            # Add ms_unprocessed to hdf5 file
            export_unprocessed_ms1 = (
                self.mass_spectra.parameters.lc_ms.export_unprocessed_ms1
            )
            if self.mass_spectra._ms_unprocessed and export_unprocessed_ms1:
                if "ms_unprocessed" not in hdf_handle or overwrite:
                    if "ms_unprocessed" in hdf_handle and overwrite:
                        del hdf_handle["ms_unprocessed"]
                    ms_unprocessed_group = hdf_handle.create_group("ms_unprocessed")
                else:
                    ms_unprocessed_group = hdf_handle.get("ms_unprocessed")
                for k, v in self.mass_spectra._ms_unprocessed.items():
                    if str(k) not in ms_unprocessed_group or overwrite:
                        if str(k) in ms_unprocessed_group and overwrite:
                            del ms_unprocessed_group[str(k)]
                        array = np.array(v)
                        column_labels = (
                            list(v.columns)
                            if hasattr(v, "columns")
                            else ["scan", "mz", "intensity"]
                        )
                        ms_dset = ms_unprocessed_group.create_dataset(
                            str(k),
                            data=array,
                            **hdf5_dataset_kwargs(array.shape, compression=compression),
                        )
                        ms_dset.attrs["column_labels"] = json.dumps(column_labels)

            # Add LCMS mass features to hdf5 file
            self._save_mass_features_to_hdf5(
                hdf_handle,
                group_name="mass_features",
                overwrite=overwrite,
                compression=compression,
            )
            self._save_mass_features_to_hdf5(
                hdf_handle,
                group_name="induced_mass_features",
                overwrite=overwrite,
                compression=compression,
            )

            # Add EIC data to hdf5 file
            export_eics = self.mass_spectra.parameters.lc_ms.export_eics
            if len(self.mass_spectra.eics) > 0 and export_eics:
                if "eics" not in hdf_handle or overwrite:
                    if "eics" in hdf_handle and overwrite:
                        del hdf_handle["eics"]
                    eic_group = hdf_handle.create_group("eics")
                else:
                    eic_group = hdf_handle.get("eics")

                # Use the static helper method to save the EICs
                self._save_eics_dict_to_hdf5(
                    self.mass_spectra.eics,
                    eic_group,
                    overwrite,
                    compression=compression,
                )

            # Add ms2_search results to hdf5 file (parameterized)
            if len(self.mass_spectra.spectral_search_results) > 0:
                if "spectral_search_results" not in hdf_handle or overwrite:
                    if "spectral_search_results" in hdf_handle and overwrite:
                        del hdf_handle["spectral_search_results"]
                    spectral_search_results = hdf_handle.create_group(
                        "spectral_search_results"
                    )
                else:
                    spectral_search_results = hdf_handle.get("spectral_search_results")
                # Create group for each search result by ms2_scan / precursor_mz
                for k, v in self.mass_spectra.spectral_search_results.items():
                    # TODO KRH: Fix to handle if export_only_relevant and k not in relevant_scan_numbers: continue!
                    if str(k) not in spectral_search_results or overwrite:
                        if str(k) in spectral_search_results and overwrite:
                            del spectral_search_results[str(k)]
                        spectral_search_results.create_group(str(k))
                        for k2, v2 in v.items():
                            spectral_search_results[str(k)].create_group(str(k2))
                            spectral_search_results[str(k)][str(k2)].attrs[
                                "precursor_mz"
                            ] = v2.precursor_mz
                            spectral_search_results[str(k)][str(k2)].attrs[
                                "query_spectrum_id"
                            ] = v2.query_spectrum_id
                            # Loop through each of the attributes and add them as datasets (if array)
                            for k3, v3 in v2.__dict__.items():
                                if v3 is not None and k3 not in [
                                    "query_spectrum",
                                    "precursor_mz",
                                    "query_spectrum_id",
                                ]:
                                    if (
                                        k3 == "query_frag_types"
                                        or k3 == "ref_frag_types"
                                    ):
                                        v3 = [", ".join(x) for x in v3]
                                    if all(v3 is not None for v3 in v3):
                                        array = np.array(v3)
                                    if array.dtype.str[0:2] == "<U":
                                        array = array.astype("S")
                                    spectral_search_results[str(k)][
                                        str(k2)
                                    ].create_dataset(
                                        str(k3),
                                        data=array,
                                        **hdf5_dataset_kwargs(
                                            array.shape, compression=compression
                                        ),
                                    )

            # Save parameters as separate json
            if save_parameters:
                # Check if parameter_format is valid
                if parameter_format not in ["json", "toml"]:
                    raise ValueError("parameter_format must be 'json' or 'toml'")

                if parameter_format == "json":
                    dump_lcms_settings_json(
                        filename=self.output_file.with_suffix(".json"),
                        lcms_obj=self.mass_spectra,
                    )
                elif parameter_format == "toml":
                    dump_lcms_settings_toml(
                        filename=self.output_file.with_suffix(".toml"),
                        lcms_obj=self.mass_spectra,
                    )


class LCMSMetabolomicsExport(LCMSExport):
    """A class to export LCMS metabolite data.

    This class provides methods to export LCMS metabolite data to various formats
    (CSV/Parquet reports, HDF5) and summarize the metabolite report.

    Parameters
    ----------
    out_file_path : str | Path
        The output file path, do not include the file extension.
    mass_spectra : object
        The high resolution mass spectra object.
    """

    def __init__(self, out_file_path, mass_spectra):
        super().__init__(out_file_path, mass_spectra)
        self.ion_type_dict = MolecularFormulaCalc.ion_type_dict

    @staticmethod
    def get_ion_formula(neutral_formula, ion_type):
        """From a neutral formula and an ion type, return the formula of the ion.

        Notes
        -----
        Delegates to
        :meth:`corems.molecular_formula.calc.MolecularFormulaCalc.MolecularFormulaCalc.get_ion_formula`.

        Parameters
        ----------
        neutral_formula : str
            The neutral formula, this should be a string form from the MolecularFormula class
            (e.g. 'C2 H4 O2', isotopes OK), or simple string (e.g. 'C2H4O2', no isotope handling in this case).
            In the case of a simple string, the atoms are parsed based on the presence of capital letters,
            e.g. MgCl2 is parsed as 'Mg Cl2.
        ion_type : str
            The ion type, e.g. 'protonated', '[M+H]+', '[M+Na]+', etc.
            See ``MolecularFormulaCalc.ion_type_dict`` for the available ion types.

        Returns
        -------
        str
            The formula of the ion as a string (like 'C2 H4 O2'); or None if the neutral_formula is not a string.
        """
        return MolecularFormulaCalc.get_ion_formula(neutral_formula, ion_type)

    @staticmethod
    def precursor_mz_from_formula(neutral_formula, ion_type, charge=None):
        """Calculated precursor m/z from neutral formula and adduct / ion type.

        Notes
        -----
        Delegates to
        :meth:`corems.molecular_formula.calc.MolecularFormulaCalc.MolecularFormulaCalc.precursor_mz_from_formula`.
        """
        return MolecularFormulaCalc.precursor_mz_from_formula(
            neutral_formula, ion_type, charge=charge
        )

    @staticmethod
    def get_isotope_type(ion_formula):
        """From an ion formula, return the 13C isotope type of the ion.

        Notes
        -----
        This is a static method.
        If the ion_formula is not a string, this method will return None.
        This is currently only functional for 13C isotopes.

        Parameters
        ----------
        ion_formula : str
            The formula of the ion, expected to be a string like 'C2 H4 O2'.

        Returns
        -------
        str
            The isotope type of the ion, e.g. '13C1', '13C2', etc; or None if the ion_formula does not contain a 13C isotope.

        Raises
        ------
        ValueError
            If the ion_formula is not a string.
        """
        if not isinstance(ion_formula, str):
            return None

        if re.search(r"\s", ion_formula):
            ion_formula = MolecularFormula(ion_formula, ion_charge=0)
        else:
            raise ValueError('ion_formula should be a string like "C2 H4 O2"')
        ion_formula_dict = ion_formula.to_dict().copy()

        try:
            iso_class = "13C" + str(ion_formula_dict.pop("13C"))
        except KeyError:
            iso_class = None

        return iso_class

    def report_to_csv(self, molecular_metadata=None):
        """Create a report of the mass features and their annotations and save it as a CSV file.

        Parameters
        ----------
        molecular_metadata : dict, optional
            The molecular metadata. Default is None.
        """
        report = self.to_report(molecular_metadata=molecular_metadata)
        out_file = self.output_file.with_suffix(".csv")
        report.to_csv(out_file, index=False)

    def report_to_parquet(self, molecular_metadata=None):
        """Create a report of the mass features and their annotations and save it as a Parquet file.

        Parameters
        ----------
        molecular_metadata : dict, optional
            The molecular metadata. Default is None.

        Notes
        -----
        Requires ``pyarrow`` (or ``fastparquet``) for pandas Parquet I/O.
        Shared by metabolomics and lipidomics exporters via inheritance.
        """
        report = self.to_report(molecular_metadata=molecular_metadata)
        out_file = self.output_file.with_suffix(".parquet")
        report.to_parquet(out_file, index=False)

    def clean_ms1_report(self, ms1_summary_full):
        """Clean the MS1 report.

        Parameters
        ----------
        ms1_summary_full : DataFrame
            The full MS1 summary DataFrame.

        Returns
        -------
        DataFrame
            The cleaned MS1 summary DataFrame.
        """
        ms1_summary_full = ms1_summary_full.reset_index()
        cols_to_keep = [
            "mf_id",
            "Molecular Formula",
            "Ion Type",
            "Calculated m/z",
            "m/z Error (ppm)",
            "m/z Error Score",
            "Is Isotopologue",
            "Isotopologue Similarity",
            "Confidence Score",
        ]
        ms1_summary = ms1_summary_full[cols_to_keep].copy()
        ms1_summary["ion_formula"] = [
            self.get_ion_formula(f, a)
            for f, a in zip(ms1_summary["Molecular Formula"], ms1_summary["Ion Type"])
        ]
        ms1_summary["isotopologue_type"] = [
            self.get_isotope_type(f) for f in ms1_summary["ion_formula"].tolist()
        ]

        # Keep MS1 neutral Molecular Formula so it is not confused with library formulas
        # from MS2 spectral metadata.
        ms1_summary = ms1_summary[
            [
                "mf_id",
                "ion_formula",
                "isotopologue_type",
                "Molecular Formula",
                "Calculated m/z",
                "m/z Error (ppm)",
                "m/z Error Score",
                "Isotopologue Similarity",
                "Confidence Score",
            ]
        ]

        # Set the index to mf_id
        ms1_summary = ms1_summary.set_index("mf_id")

        return ms1_summary

    def summarize_ms2_report(self, ms2_annot_report):
        """
        Summarize the MS2 report.

        Parameters
        ----------
        ms2_annot_report : DataFrame
            The MS2 annotation DataFrame with all annotations, output of mass_features_ms2_annot_to_df.

        Returns
        -------
        """

    def summarize_metabolomics_report(self, ms2_annot_report):
        """Summarize the MS2 hits for a metabolomics report

        Parameters
        ----------
        ms2_annot : DataFrame
            The MS2 annotation DataFrame with all annotations.

        Returns
        -------
        DataFrame
            The summarized metabolomics report.
        """
        columns_to_drop = [
            "precursor_mz",
            "precursor_mz_error_ppm",
            "cas",
            "data_id",
            "iupac_name",
            "traditional_name",
            "common_name",
            "casno",
        ]
        ms2_annot = ms2_annot_report.drop(
            columns=[col for col in columns_to_drop if col in ms2_annot_report.columns]
        )

        # Prepare information about the search results, pulling out the best hit for the single report
        # Group by mf_id,ref_mol_id grab row with highest entropy similarity
        ms2_annot = ms2_annot.reset_index()
        # Add column called "n_spectra_contributing" that is the number of unique values in query_spectrum_id per mf_id,ref_mol_id
        ms2_annot["n_spectra_contributing"] = ms2_annot.groupby(
            ["mf_id", "ref_mol_id"]
        )["query_spectrum_id"].transform("nunique")
        # Sort by entropy similarity
        ms2_annot = ms2_annot.sort_values(
            by=["mf_id", "ref_mol_id", "entropy_similarity"],
            ascending=[True, True, False],
        )
        best_entropy = ms2_annot.drop_duplicates(
            subset=["mf_id", "ref_mol_id"], keep="first"
        )

        return best_entropy

    def clean_ms2_report(self, metabolite_summary):
        """Clean the MS2 report.

        Parameters
        ----------
        metabolite_summary : DataFrame
            The full metabolomics summary DataFrame.

        Returns
        -------
        DataFrame
            The cleaned metabolomics summary DataFrame.
        """
        metabolite_summary = metabolite_summary.reset_index()
        # Library (MS2 metadata) formulas — keep separate from MS1 search fields
        metabolite_summary["library_ion_formula"] = [
            self.get_ion_formula(f, a)
            for f, a in zip(
                metabolite_summary["formula"], metabolite_summary["ref_ion_type"]
            )
        ]
        metabolite_summary = metabolite_summary.rename(
            columns={"formula": "library_formula"}
        )

        col_order = [
            "mf_id",
            "library_ion_formula",
            "ref_ion_type",
            "library_formula",
            "inchikey",
            "name",
            "inchi",
            "chebi",
            "smiles",
            "kegg",
            "cas",
            "database_name",
            "ref_ms_id",
            "entropy_similarity",
            "ref_mz_in_query_fract",
            "n_spectra_contributing",
        ]

        # Reorder columns
        metabolite_summary = metabolite_summary[
            [col for col in col_order if col in metabolite_summary.columns]
        ]

        # Convert chebi (if present) to int:
        if "chebi" in metabolite_summary.columns:
            metabolite_summary["chebi"] = metabolite_summary["chebi"].astype(
                "Int64", errors="ignore"
            )

        # Set the index to mf_id
        metabolite_summary = metabolite_summary.set_index("mf_id")

        return metabolite_summary

    def combine_reports(self, mf_report, ms1_annot_report, ms2_annot_report):
        """Combine the mass feature report with the MS1 and MS2 reports.

        Parameters
        ----------
        mf_report : DataFrame
            The mass feature report DataFrame.
        ms1_annot_report : DataFrame
            The MS1 annotation report DataFrame.
        ms2_annot_report : DataFrame
            The MS2 annotation report DataFrame.

        Notes
        -----
        ``Molecular Formula`` / ``Ion Formula`` come only from MS1 molecular
        formula search. MS2 spectral library formulas are exposed as
        ``Library Molecular Formula`` / ``Library Ion Formula``.
        When MS1 and MS2 match (same ion formula), the library formula columns
        are cleared so they do not repeat the MS1 values on that row.
        """
        # If there is an ms1_annot_report, merge it with the mf_report
        if ms1_annot_report is not None and not ms1_annot_report.empty:
            # MS1 has been run and has molecular formula information
            mf_report = pd.merge(
                mf_report,
                ms1_annot_report,
                how="left",
                on=["mf_id", "isotopologue_type"],
            )
        if ms2_annot_report is not None:
            # Prefer joining MS2 hits to matching MS1 ion formula when both exist.
            # MS2 uses library_ion_formula so MS1 Ion Formula is not overwritten.
            if (
                "ion_formula" in mf_report.columns
                and "library_ion_formula" in ms2_annot_report.columns
            ):
                # pull out the records without ion_formula and merge on mf_id only
                mf_no_ion_formula = mf_report[mf_report["ion_formula"].isna()]
                mf_no_ion_formula = (
                    mf_no_ion_formula.drop(columns=["ion_formula"])
                    if "ion_formula" in mf_no_ion_formula.columns
                    else mf_no_ion_formula
                )
                mf_no_ion_formula = pd.merge(
                    mf_no_ion_formula, ms2_annot_report, how="left", on=["mf_id"]
                )

                # pull out the records with ion_formula and merge on mf_id + formula match
                mf_with_ion_formula = mf_report[~mf_report["ion_formula"].isna()]
                mf_with_ion_formula = pd.merge(
                    mf_with_ion_formula,
                    ms2_annot_report,
                    how="left",
                    left_on=["mf_id", "ion_formula"],
                    right_on=["mf_id", "library_ion_formula"],
                )

                # put back together
                mf_report = pd.concat([mf_no_ion_formula, mf_with_ion_formula])
            else:
                # Fall back to merging on mf_id only (robust when ion_formula missing)
                mf_report = pd.merge(
                    mf_report, ms2_annot_report, how="left", on=["mf_id"]
                )

        # Rename colums
        rename_dict = {
            "mf_id": "Mass Feature ID",
            "scan_time": "Retention Time (min)",
            "mz": "m/z",
            "apex_scan": "Apex Scan Number",
            "intensity": "Intensity",
            "persistence": "Persistence",
            "area": "Area",
            "half_height_width": "Half Height Width (min)",
            "tailing_factor": "Tailing Factor",
            "dispersity_index": "Dispersity Index",
            "ms2_spectrum": "MS2 Spectrum",
            "monoisotopic_mf_id": "Monoisotopic Mass Feature ID",
            "isotopologue_type": "Isotopologue Type",
            "mass_spectrum_deconvoluted_parent": "Is Largest Ion after Deconvolution",
            "associated_mass_features": "Associated Mass Features after Deconvolution",
            "ion_formula": "Ion Formula",
            "library_ion_formula": "Library Ion Formula",
            "library_formula": "Library Molecular Formula",
            "ref_ion_type": "Library Ion Type",
            "annot_level": "Lipid Annotation Level",
            "lipid_molecular_species_id": "Lipid Molecular Species",
            "lipid_summed_name": "Lipid Species",
            "lipid_subclass": "Lipid Subclass",
            "lipid_class": "Lipid Class",
            "lipid_category": "Lipid Category",
            "entropy_similarity": "Entropy Similarity",
            "ref_mz_in_query_fract": "Library mzs in Query (fraction)",
            "n_spectra_contributing": "Spectra with Annotation (n)",
        }
        mf_report = mf_report.rename(columns=rename_dict)

        # When MS1 and MS2 co-annotate the same ion/molecular formula, library formula
        # columns only repeat MS1 fields — clear them so the row is not redundant.
        # Keep Library * columns populated for MS2-only (or mismatched) hits.
        if (
            "Ion Formula" in mf_report.columns
            and "Library Ion Formula" in mf_report.columns
        ):
            ion_match = (
                mf_report["Ion Formula"].notna()
                & mf_report["Library Ion Formula"].notna()
                & (mf_report["Ion Formula"] == mf_report["Library Ion Formula"])
            )
            mf_report.loc[ion_match, "Library Ion Formula"] = pd.NA
            if "Library Molecular Formula" in mf_report.columns:
                mf_report.loc[ion_match, "Library Molecular Formula"] = pd.NA
        elif (
            "Molecular Formula" in mf_report.columns
            and "Library Molecular Formula" in mf_report.columns
        ):
            mol_match = (
                mf_report["Molecular Formula"].notna()
                & mf_report["Library Molecular Formula"].notna()
                & (
                    mf_report["Molecular Formula"]
                    == mf_report["Library Molecular Formula"]
                )
            )
            mf_report.loc[mol_match, "Library Molecular Formula"] = pd.NA
            if "Library Ion Formula" in mf_report.columns:
                mf_report.loc[mol_match, "Library Ion Formula"] = pd.NA

        mf_report["Sample Name"] = self.mass_spectra.sample_name
        mf_report["Polarity"] = self.mass_spectra.polarity
        mf_report = mf_report[
            ["Mass Feature ID", "Sample Name", "Polarity"]
            + [
                col
                for col in mf_report.columns
                if col not in ["Mass Feature ID", "Sample Name", "Polarity"]
            ]
        ]

        # Reorder rows by "Mass Feature ID", then "Entropy Similarity" (descending), then "Confidence Score" (descending)
        if (
            "Entropy Similarity" in mf_report.columns
            and "Confidence Score" in mf_report.columns
        ):
            mf_report = mf_report.sort_values(
                by=["Mass Feature ID", "Entropy Similarity", "Confidence Score"],
                ascending=[True, False, False],
            )
        elif "Entropy Similarity" in mf_report.columns:
            mf_report = mf_report.sort_values(
                by=["Mass Feature ID", "Entropy Similarity"],
                ascending=[True, False],
            )
        elif "Confidence Score" in mf_report.columns:
            mf_report = mf_report.sort_values(
                by=["Mass Feature ID", "Confidence Score"],
                ascending=[True, False],
            )
        # If neither "Entropy Similarity" nor "Confidence Score" are in the columns, just sort by "Mass Feature ID"
        else:
            mf_report = mf_report.sort_values("Mass Feature ID")

        # Reset index
        mf_report = mf_report.reset_index(drop=True)

        return mf_report

    def to_report(self, molecular_metadata=None, suppress_warnings=False):
        """Create a report of the mass features and their annotations.

        Parameters
        ----------
        molecular_metadata : dict, optional
            The molecular metadata. Default is None.
        suppress_warnings : bool, optional
            If True, suppresses warnings from mass_features_ms2_annot_to_df.
            Default is False.

        Returns
        -------
        DataFrame
            The report as a Pandas DataFrame.
        """
        # Get mass feature dataframe
        mf_report = self.mass_spectra.mass_features_to_df()
        mf_report = mf_report.reset_index(drop=False)

        # Get and clean ms1 annotation dataframe
        ms1_annot_report = self.mass_spectra.mass_features_ms1_annot_to_df(
            suppress_warnings=suppress_warnings
        )
        if ms1_annot_report is not None:
            ms1_annot_report = ms1_annot_report.copy()
            ms1_annot_report = self.clean_ms1_report(ms1_annot_report)
            ms1_annot_report = ms1_annot_report.reset_index(drop=False)
        else:
            ms1_annot_report = None

        # Get, summarize, and clean ms2 annotation dataframe
        ms2_annot_report = self.mass_spectra.mass_features_ms2_annot_to_df(
            molecular_metadata=molecular_metadata, suppress_warnings=suppress_warnings
        )
        if ms2_annot_report is not None and molecular_metadata is not None:
            ms2_annot_report = self.summarize_metabolomics_report(ms2_annot_report)
            ms2_annot_report = self.clean_ms2_report(ms2_annot_report)
            ms2_annot_report = ms2_annot_report.dropna(axis=1, how="all")
            ms2_annot_report = ms2_annot_report.reset_index(drop=False)
        else:
            ms2_annot_report = None

        report = self.combine_reports(
            mf_report=mf_report,
            ms1_annot_report=ms1_annot_report,
            ms2_annot_report=ms2_annot_report,
        )

        return report


class LipidomicsExport(LCMSMetabolomicsExport):
    """A class to export lipidomics data.

    This class provides methods to export lipidomics data to various formats
    (CSV/Parquet reports, HDF5) and summarize the lipid report.

    Parameters
    ----------
    out_file_path : str | Path
        The output file path, do not include the file extension.
    mass_spectra : object
        The high resolution mass spectra object.
    """

    def __init__(self, out_file_path, mass_spectra):
        super().__init__(out_file_path, mass_spectra)

    def summarize_lipid_report(self, ms2_annot):
        """Summarize the lipid report.

        Parameters
        ----------
        ms2_annot : DataFrame
            The MS2 annotation DataFrame with all annotations.

        Returns
        -------
        DataFrame
            The summarized lipid report.
        """
        # Drop unnecessary columns for easier viewing
        columns_to_drop = [
            "precursor_mz",
            "precursor_mz_error_ppm",
            "ref_mol_id",
            "ref_precursor_mz",
            "cas",
            "inchikey",
            "inchi",
            "chebi",
            "smiles",
            "kegg",
            "data_id",
            "iupac_name",
            "traditional_name",
            "common_name",
            "casno",
        ]
        ms2_annot = ms2_annot.drop(
            columns=[col for col in columns_to_drop if col in ms2_annot.columns]
        )

        # If ion_types_excluded is not empty, remove those ion types
        ion_types_excluded = self.mass_spectra.parameters.mass_spectrum[
            "ms2"
        ].molecular_search.ion_types_excluded
        if len(ion_types_excluded) > 0:
            ms2_annot = ms2_annot[~ms2_annot["ref_ion_type"].isin(ion_types_excluded)]

        # If mf_id is not present, check that the index name is mf_id and reset the index
        if "mf_id" not in ms2_annot.columns:
            if ms2_annot.index.name == "mf_id":
                ms2_annot = ms2_annot.reset_index()
            else:
                raise ValueError("mf_id is not present in the dataframe")

        # Attempt to get consensus annotations to the MLF level
        mlf_results_all = []
        for mf_id in ms2_annot["mf_id"].unique():
            mlf_results_perid = []
            ms2_annot_mf = ms2_annot[ms2_annot["mf_id"] == mf_id].copy()
            ms2_annot_mf["n_spectra_contributing"] = (
                ms2_annot_mf.query_spectrum_id.nunique()
            )

            for query_scan in ms2_annot["query_spectrum_id"].unique():
                ms2_annot_sub = ms2_annot_mf[
                    ms2_annot_mf["query_spectrum_id"] == query_scan
                ].copy()

                if ms2_annot_sub["lipid_summed_name"].nunique() == 1:
                    # If there is only one lipid_summed_name, let's try to get consensus molecular species annotation
                    if ms2_annot_sub["lipid_summed_name"].nunique() == 1:
                        ms2_annot_sub["entropy_max"] = (
                            ms2_annot_sub["entropy_similarity"]
                            == ms2_annot_sub["entropy_similarity"].max()
                        )
                        ms2_annot_sub["ref_match_fract_max"] = (
                            ms2_annot_sub["ref_mz_in_query_fract"]
                            == ms2_annot_sub["ref_mz_in_query_fract"].max()
                        )
                        ms2_annot_sub["frag_max"] = ms2_annot_sub[
                            "query_frag_types"
                        ].apply(lambda x: True if "MLF" in x else False)

                        # New column that looks if there is a consensus between the ranks (one row that is highest in all ranks)
                        ms2_annot_sub["consensus"] = ms2_annot_sub[
                            ["entropy_max", "ref_match_fract_max", "frag_max"]
                        ].all(axis=1)

                        # If there is a consensus, take the row with the highest entropy_similarity
                        if ms2_annot_sub["consensus"].any():
                            ms2_annot_sub = ms2_annot_sub[
                                ms2_annot_sub["entropy_similarity"]
                                == ms2_annot_sub["entropy_similarity"].max()
                            ].head(1)
                            mlf_results_perid.append(ms2_annot_sub)
            if len(mlf_results_perid) == 0:
                mlf_results_perid = pd.DataFrame()
            else:
                mlf_results_perid = pd.concat(mlf_results_perid)
                if mlf_results_perid["name"].nunique() == 1:
                    mlf_results_perid = mlf_results_perid[
                        mlf_results_perid["entropy_similarity"]
                        == mlf_results_perid["entropy_similarity"].max()
                    ].head(1)
                else:
                    mlf_results_perid = pd.DataFrame()
                mlf_results_all.append(mlf_results_perid)

        # These are the consensus annotations to the MLF level
        if len(mlf_results_all) > 0:
            mlf_results_all = pd.concat(mlf_results_all)
            mlf_results_all["annot_level"] = mlf_results_all["structure_level"]
        else:
            # Make an empty dataframe
            mlf_results_all = ms2_annot.head(0)

        # For remaining mf_ids, try to get a consensus annotation to the species level
        species_results_all = []
        # Remove mf_ids that have consensus annotations to the MLF level
        ms2_annot_spec = ms2_annot[
            ~ms2_annot["mf_id"].isin(mlf_results_all["mf_id"].unique())
        ]
        for mf_id in ms2_annot_spec["mf_id"].unique():
            # Do all the hits have the same lipid_summed_name?
            ms2_annot_sub = ms2_annot_spec[ms2_annot_spec["mf_id"] == mf_id].copy()
            ms2_annot_sub["n_spectra_contributing"] = len(ms2_annot_sub)

            if ms2_annot_sub["lipid_summed_name"].nunique() == 1:
                # Grab the highest entropy_similarity result
                ms2_annot_sub = ms2_annot_sub[
                    ms2_annot_sub["entropy_similarity"]
                    == ms2_annot_sub["entropy_similarity"].max()
                ].head(1)
                species_results_all.append(ms2_annot_sub)

        # These are the consensus annotations to the species level
        if len(species_results_all) > 0:
            species_results_all = pd.concat(species_results_all)
            species_results_all["annot_level"] = "species"
        else:
            # Make an empty dataframe
            species_results_all = ms2_annot.head(0)

        # Deal with the remaining mf_ids that do not have consensus annotations to the species level or MLF level
        # Remove mf_ids that have consensus annotations to the species level
        ms2_annot_remaining = ms2_annot_spec[
            ~ms2_annot_spec["mf_id"].isin(species_results_all["mf_id"].unique())
        ]
        no_consensus = []
        for mf_id in ms2_annot_remaining["mf_id"].unique():
            id_sub = []
            id_no_con = []
            ms2_annot_sub_mf = ms2_annot_remaining[
                ms2_annot_remaining["mf_id"] == mf_id
            ].copy()
            for query_scan in ms2_annot_sub_mf["query_spectrum_id"].unique():
                ms2_annot_sub = ms2_annot_sub_mf[
                    ms2_annot_sub_mf["query_spectrum_id"] == query_scan
                ].copy()

                # New columns for ranking [HIGHER RANK = BETTER]
                ms2_annot_sub["entropy_max"] = (
                    ms2_annot_sub["entropy_similarity"]
                    == ms2_annot_sub["entropy_similarity"].max()
                )
                ms2_annot_sub["ref_match_fract_max"] = (
                    ms2_annot_sub["ref_mz_in_query_fract"]
                    == ms2_annot_sub["ref_mz_in_query_fract"].max()
                )
                ms2_annot_sub["frag_max"] = ms2_annot_sub["query_frag_types"].apply(
                    lambda x: True if "MLF" in x else False
                )

                # New column that looks if there is a consensus between the ranks (one row that is highest in all ranks)
                ms2_annot_sub["consensus"] = ms2_annot_sub[
                    ["entropy_max", "ref_match_fract_max", "frag_max"]
                ].all(axis=1)
                ms2_annot_sub_con = ms2_annot_sub[ms2_annot_sub["consensus"]]
                id_sub.append(ms2_annot_sub_con)
                id_no_con.append(ms2_annot_sub)
            id_sub = pd.concat(id_sub)
            id_no_con = pd.concat(id_no_con)

            # Scenario 1: Multiple scans are being resolved to different MLFs [could be coelutions and should both be kept and annotated to MS level]
            if (
                id_sub["query_frag_types"]
                .apply(lambda x: True if "MLF" in x else False)
                .all()
                and len(id_sub) > 0
            ):
                idx = id_sub.groupby("name")["entropy_similarity"].idxmax()
                id_sub = id_sub.loc[idx]
                # Reorder so highest entropy_similarity is first
                id_sub = id_sub.sort_values("entropy_similarity", ascending=False)
                id_sub["annot_level"] = id_sub["structure_level"]
                no_consensus.append(id_sub)

            # Scenario 2: Multiple scans are being resolved to different species, keep both and annotate to appropriate level
            elif len(id_sub) == 0:
                for lipid_summed_name in id_no_con["lipid_summed_name"].unique():
                    summed_sub = id_no_con[
                        id_no_con["lipid_summed_name"] == lipid_summed_name
                    ]
                    # Any consensus to MLF?
                    if summed_sub["consensus"].any():
                        summed_sub = summed_sub[summed_sub["consensus"]]
                        summed_sub["annot_level"] = summed_sub["structure_level"]
                        no_consensus.append(summed_sub)
                    else:
                        # Grab the highest entropy_similarity, if there are multiple, grab the first one
                        summed_sub = summed_sub[
                            summed_sub["entropy_similarity"]
                            == summed_sub["entropy_similarity"].max()
                        ].head(1)
                        # get first row
                        summed_sub["annot_level"] = "species"
                        summed_sub["name"] = ""
                        no_consensus.append(summed_sub)
            else:
                raise ValueError("Unexpected scenario for summarizing mf_id: ", mf_id)

        if len(no_consensus) > 0:
            no_consensus = pd.concat(no_consensus)
        else:
            no_consensus = ms2_annot.head(0)

        # Combine all the consensus annotations and reformat the dataframe for output
        species_results_all = species_results_all.drop(columns=["name"])
        species_results_all["lipid_molecular_species_id"] = ""
        mlf_results_all["lipid_molecular_species_id"] = mlf_results_all["name"]
        no_consensus["lipid_molecular_species_id"] = no_consensus["name"]
        consensus_annotations = pd.concat(
            [mlf_results_all, species_results_all, no_consensus]
        )
        consensus_annotations = consensus_annotations.sort_values(
            "mf_id", ascending=True
        )
        cols_to_keep = [
            "mf_id",
            "ref_ion_type",
            "entropy_similarity",
            "ref_mz_in_query_fract",
            "lipid_molecular_species_id",
            "lipid_summed_name",
            "lipid_subclass",
            "lipid_class",
            "lipid_category",
            "formula",
            "annot_level",
            "n_spectra_contributing",
        ]
        consensus_annotations = consensus_annotations[cols_to_keep]
        consensus_annotations = consensus_annotations.set_index("mf_id")

        return consensus_annotations

    def clean_ms2_report(self, lipid_summary):
        """Clean the MS2 report.

        Parameters
        ----------
        lipid_summary : DataFrame
            The full lipid summary DataFrame.

        Returns
        -------
        DataFrame
            The cleaned lipid summary DataFrame.
        """
        lipid_summary = lipid_summary.reset_index()
        # Library (MS2 metadata) formulas — keep separate from MS1 search fields
        lipid_summary["library_ion_formula"] = [
            self.get_ion_formula(f, a)
            for f, a in zip(lipid_summary["formula"], lipid_summary["ref_ion_type"])
        ]
        lipid_summary = lipid_summary.rename(columns={"formula": "library_formula"})

        # Reorder columns
        lipid_summary = lipid_summary[
            [
                "mf_id",
                "library_ion_formula",
                "ref_ion_type",
                "library_formula",
                "annot_level",
                "lipid_molecular_species_id",
                "lipid_summed_name",
                "lipid_subclass",
                "lipid_class",
                "lipid_category",
                "entropy_similarity",
                "ref_mz_in_query_fract",
                "n_spectra_contributing",
            ]
        ]

        # Set the index to mf_id
        lipid_summary = lipid_summary.set_index("mf_id")

        return lipid_summary

    def to_report(self, molecular_metadata=None):
        """Create a report of the mass features and their annotations.

        Parameters
        ----------
        molecular_metadata : dict, optional
            The molecular metadata. Default is None.

        Returns
        -------
        DataFrame
            The report of the mass features and their annotations.

        Notes
        -----
        The report will contain the mass features and their annotations from MS1 and MS2 (if available).
        """
        # Get mass feature dataframe
        mf_report = self.mass_spectra.mass_features_to_df()
        mf_report = mf_report.reset_index(drop=False)

        # Get and clean ms1 annotation dataframe
        ms1_annot_report = self.mass_spectra.mass_features_ms1_annot_to_df().copy()
        ms1_annot_report = self.clean_ms1_report(ms1_annot_report)
        ms1_annot_report = ms1_annot_report.reset_index(drop=False)

        # Get, summarize, and clean ms2 annotation dataframe
        ms2_annot_report = self.mass_spectra.mass_features_ms2_annot_to_df(
            molecular_metadata=molecular_metadata
        )
        if ms2_annot_report is not None and molecular_metadata is not None:
            ms2_annot_report = self.summarize_lipid_report(ms2_annot_report)
            ms2_annot_report = self.clean_ms2_report(ms2_annot_report)
            ms2_annot_report = ms2_annot_report.dropna(axis=1, how="all")
            ms2_annot_report = ms2_annot_report.reset_index(drop=False)
        report = self.combine_reports(
            mf_report=mf_report,
            ms1_annot_report=ms1_annot_report,
            ms2_annot_report=ms2_annot_report,
        )
        return report


class LCMSCollectionExport:
    """A class to export an LCMS collection to HDF5 or Parquet format.

    This class provides methods to export collection-level data from multi-sample LC-MS
    experiments to HDF5 or Parquet files. It handles the export of metadata, retention time
    alignments, cluster assignments, and induced mass features (gap-filled features) across
    the collection.

    The exporter is designed to work with LCMSCollection objects and complements the individual
    LCMSExport class by focusing on collection-wide data rather than individual sample data.

    Parameters
    ----------
    out_file_path : str | Path
        The output file path, do not include the file extension. The .hdf5 / .parquet
        extensions are added automatically as needed.
    mass_spectra_collection : LCMSCollection
        The LCMS collection object containing multiple LCMS samples with processed mass features,
        alignments, and clustering information.

    Attributes
    ----------
    out_file_path : Path
        The output file path as a Path object.
    mass_spectra_collection : LCMSCollection
        The LCMS collection object to be exported.

    Methods
    -------
    export_to_hdf5(overwrite=False)
        Export the LCMS collection to an HDF5 file with collection-level data.
    export_to_parquet(overwrite=False)
        Export collection-level tabular datasets to Parquet files.

    Notes
    -----
    This class exports collection-level data including:
    - Sample manifest (metadata about all samples in the collection)
    - Retention time alignment data (if RT alignment has been performed)
    - Cluster assignments (consensus mass feature groupings across samples)
    - Induced mass features (gap-filled features saved to individual LCMS object HDF5 files)

    Individual sample data (mass spectra, mass features, EICs, etc.) should be exported
    separately using the LCMSExport class for each LCMS object in the collection.

    Examples
    --------
    Export a collection after clustering and gap-filling:

    >>> from corems.mass_spectra.output.export import LCMSCollectionExporter
    >>> exporter = LCMSCollectionExporter("my_collection", lcms_collection)
    >>> exporter.export_to_hdf5(overwrite=True)

    The resulting HDF5 file will contain collection-level metadata and can be used
    to reconstruct the collection state for further analysis.

    See Also
    --------
    LCMSExport : Export individual LCMS objects to HDF5
    LCMSCollection : The collection object being exported
    """

    def __init__(self, out_file_path, mass_spectra_collection):
        self.out_file_path = Path(out_file_path)
        self.mass_spectra_collection = mass_spectra_collection

    def export_to_hdf5(
        self,
        overwrite=False,
        save_parameters=True,
        parameter_format="toml",
        update_lcms_objects=True,
    ):
        """Export the LCMS collection to an HDF5 file.

        This method saves the collection-level data to an HDF5 file, including:
        - Basic metadata (date, folder location, gap-filling status)
        - Sample manifest
        - Retention time alignments (if available)
        - Cluster assignments (if available)
        - Induced mass features for each LCMS object (if gap-filling was performed)

        Individual LCMS objects in the collection are not exported by this method.
        Use LCMSExport for exporting individual LCMS objects.

        Parameters
        ----------
        overwrite : bool, optional
            If True, overwrites the output file if it already exists and replaces
            existing groups within the HDF5 file. If False, appends new data to
            existing file without overwriting existing groups. Default is False.
        save_parameters : bool, optional
            If True, saves the collection-level parameters to a separate file in the specified format.
            Default is True.
        parameter_format : str, optional
            The format for saving parameters, either "json" or "toml". Default is "toml".
        update_lcms_objects : bool, optional
            If True, updates the individual LCMS object HDF5 files with new raw file locations and any additional
            information produced during the processing of the collection (e.g. cluster mass feature associations). Default is True.

        Notes
        -----
        The HDF5 file structure includes:
        - Attributes: date_utc, lcms_objects_folder, missing_mass_features_searched, manifest
        - Groups: rt_alignments, cluster_assignments (if available)

        Induced mass features are saved to the individual LCMS object HDF5 files
        within the .corems folder structure, not in the collection-level HDF5 file.

        Examples
        --------
        >>> exporter = LCMSCollectionExporter("my_collection", lcms_collection)
        >>> exporter.export_to_hdf5(overwrite=True)
        """
        if overwrite:
            if self.out_file_path.with_suffix(".hdf5").exists():
                self.out_file_path.with_suffix(".hdf5").unlink()

        with h5py.File(self.out_file_path.with_suffix(".hdf5"), "a") as hdf_handle:
            # Add basic attributes to the HDF5 file, always overwrite these
            timenow = str(datetime.now(timezone.utc).strftime("%d/%m/%Y %H:%M:%S %Z"))
            hdf_handle.attrs["date_utc"] = timenow
            hdf_handle.attrs["lcms_objects_folder"] = str(
                self.mass_spectra_collection.collection_parser.folder_location
            )
            hdf_handle.attrs["missing_mass_features_searched"] = (
                self.mass_spectra_collection.missing_mass_features_searched
            )
            hdf_handle.attrs["rt_aligned"] = self.mass_spectra_collection.rt_aligned
            hdf_handle.attrs["rt_alignment_attempted"] = (
                self.mass_spectra_collection.rt_alignment_attempted
            )

            # Add the manifest to the HDF5 file, always overwrite this
            hdf_handle.attrs["manifest"] = self._convert_manifest_to_json()

            # Save retention time alignments if they exist, only overwrite if specified
            self._save_rt_alignments_to_hdf5(hdf_handle, overwrite)

            # Save cluster assignments if they exist, only overwrite if specified
            self._save_cluster_assignments_to_hdf5(hdf_handle, overwrite)

            # Save consensus feature-group labels if present
            self._save_feature_group_labels_to_hdf5(hdf_handle, overwrite)

        # Save new raw file locations to each LCMS object's HDF5 file if needed
        if (
            hasattr(self.mass_spectra_collection, "raw_files_relocated")
            and self.mass_spectra_collection.raw_files_relocated
        ):
            self._update_raw_file_locations_in_hdf5()

        # Save induced mass features to the collection with associations to each individual, only if lcms_collection.missing_mass_features_searched is True
        if self.mass_spectra_collection.missing_mass_features_searched:
            self._save_induced_mass_features_to_hdf5(overwrite)
            # Save EICs for induced mass features at collection level
            self._save_induced_eics_to_hdf5(overwrite)

        # Build cluster mass feature map to know which features to update
        # This uses the same logic as process_consensus_features to determine loaded features
        cluster_mf_map = self._build_cluster_mf_map()

        # Save updated mass features for each LCMS object
        # This implements selective update: only loaded features are updated, non-cluster features are preserved
        if update_lcms_objects:
            self._save_lcms_objects_to_hdf5(cluster_mf_map, overwrite)

        # Save collection-level parameters as separate file
        if save_parameters:
            # Check if parameter_format is valid
            if parameter_format not in ["json", "toml"]:
                raise ValueError("parameter_format must be 'json' or 'toml'")

            if parameter_format == "json":
                dump_lcms_collection_settings_json(
                    filename=self.out_file_path.with_suffix(".json"),
                    lcms_collection=self.mass_spectra_collection,
                )
            elif parameter_format == "toml":
                dump_lcms_collection_settings_toml(
                    filename=self.out_file_path.with_suffix(".toml"),
                    lcms_collection=self.mass_spectra_collection,
                )

    def export_to_parquet(
        self, overwrite=False, save_parameters=True, parameter_format="toml"
    ):
        """Export collection-level LC-MS datasets to Parquet files.

        Writes next to ``out_file_path`` (same stem as the HDF5 export):

        - ``{stem}_manifest.parquet`` — sample manifest
        - ``{stem}_cluster_assignments.parquet`` — cluster labels (if present)
        - ``{stem}_mass_features.parquet`` — collection mass-features table (if present)
        - ``{stem}_rt_alignments.parquet`` — RT alignment curves (if aligned)
        - parameters as JSON or TOML when ``save_parameters`` is True

        Parameters
        ----------
        overwrite : bool, optional
            Whether to overwrite existing Parquet files. Default is False.
        save_parameters : bool, optional
            Whether to save collection parameters. Default is True.
        parameter_format : str, optional
            Parameter file format, ``'json'`` or ``'toml'``. Default is ``'toml'``.

        Notes
        -----
        Requires ``pyarrow`` (or ``fastparquet``) for pandas Parquet I/O.
        This is a tabular companion to ``export_to_hdf5``; it does not replace
        per-sample HDF5 archives or gap-fill side effects on individual LCMS files.
        """
        stem = self.out_file_path

        def _write(df, suffix):
            if df is None or df.empty:
                return
            out_path = Path(f"{stem}_{suffix}").with_suffix(".parquet")
            if out_path.exists() and not overwrite:
                return
            LCMSExport._prepare_df_for_parquet(df).to_parquet(out_path, index=False)

        # Manifest — prefer the tidy samples-as-rows dataframe
        manifest_df = getattr(self.mass_spectra_collection, "manifest_dataframe", None)
        if manifest_df is None or getattr(manifest_df, "empty", True):
            manifest = getattr(
                self.mass_spectra_collection, "manifest", None
            ) or getattr(
                getattr(self.mass_spectra_collection, "collection_parser", None),
                "manifest",
                None,
            )
            if isinstance(manifest, DataFrame):
                manifest_df = manifest
            elif isinstance(manifest, dict) and manifest:
                try:
                    # Collection manifests are sample -> attrs; transpose to rows
                    manifest_df = pd.DataFrame(manifest).T
                except ValueError:
                    manifest_df = DataFrame(
                        [{"manifest_json": self._convert_manifest_to_json()}]
                    )
            else:
                manifest_df = None

        if manifest_df is not None and not manifest_df.empty:
            _write(manifest_df.reset_index(drop=False), "manifest")

        # Cluster assignments / mass features table
        mf_df = getattr(self.mass_spectra_collection, "mass_features_dataframe", None)
        if mf_df is not None and not mf_df.empty:
            _write(mf_df.reset_index(drop=False), "mass_features")
            if "cluster" in mf_df.columns:
                cluster_df = mf_df[["cluster"]].copy().reset_index(drop=False)
                _write(cluster_df, "cluster_assignments")

        # RT alignments as long-format table
        if getattr(self.mass_spectra_collection, "rt_aligned", False) and getattr(
            self.mass_spectra_collection, "rt_alignments", None
        ):
            frames = []
            for (
                sample_idx,
                alignment_data,
            ) in self.mass_spectra_collection.rt_alignments.items():
                arr = np.asarray(alignment_data)
                if arr.ndim == 1:
                    frames.append(
                        DataFrame(
                            {
                                "sample_idx": sample_idx,
                                "point": np.arange(len(arr)),
                                "value": arr,
                            }
                        )
                    )
                elif arr.ndim == 2 and arr.shape[1] >= 2:
                    frames.append(
                        DataFrame(
                            {
                                "sample_idx": sample_idx,
                                "rt_original": arr[:, 0],
                                "rt_aligned": arr[:, 1],
                            }
                        )
                    )
                else:
                    frames.append(
                        DataFrame(
                            {
                                "sample_idx": [sample_idx],
                                "alignment_json": [json.dumps(arr.tolist())],
                            }
                        )
                    )
            if frames:
                _write(pd.concat(frames, ignore_index=True), "rt_alignments")

        if save_parameters:
            if parameter_format not in ["json", "toml"]:
                raise ValueError("parameter_format must be 'json' or 'toml'")
            if parameter_format == "json":
                dump_lcms_collection_settings_json(
                    filename=self.out_file_path.with_suffix(".json"),
                    lcms_collection=self.mass_spectra_collection,
                )
            elif parameter_format == "toml":
                dump_lcms_collection_settings_toml(
                    filename=self.out_file_path.with_suffix(".toml"),
                    lcms_collection=self.mass_spectra_collection,
                )

    def _save_rt_alignments_to_hdf5(self, hdf_handle, overwrite):
        """Save retention time alignments to HDF5 file."""
        # If no rt_alignments, return early
        if not self.mass_spectra_collection.rt_aligned:
            return

        # If rt_alignments exist, save them
        if self.mass_spectra_collection.rt_aligned:
            group_name = "rt_alignments"
            # grab dictionary of rt_alignments
            rt_alignments = self.mass_spectra_collection.rt_alignments

        if rt_alignments:
            # Check if group exists and handle overwrite logic
            if group_name in hdf_handle:
                if not overwrite:
                    return
                del hdf_handle[group_name]

            grp = hdf_handle.create_group(group_name)

            # Save each alignment as a dataset
            for sample_idx, alignment_data in rt_alignments.items():
                grp.create_dataset(str(sample_idx), data=alignment_data)

    def _convert_manifest_to_json(self):
        """Clean the manifest for export to HDF5."""
        manifest = self.mass_spectra_collection.collection_parser.manifest

        # Process the manifest to convert numpy.bool_ or bool values for the 'use_rt_alignment' key
        def convert_bool_values(data):
            if isinstance(data, dict):
                # Process each key-value pair recursively
                return {
                    k: (
                        int(v)
                        if k == "use_rt_alignment" and isinstance(v, (bool, np.bool_))
                        else convert_bool_values(v)
                    )
                    for k, v in data.items()
                }
            elif isinstance(data, list):
                # Recursively process lists
                return [convert_bool_values(item) for item in data]
            else:
                # Return non-dict/list types unchanged
                return data

        # Clean the whole manifest
        cleaned_manifest = convert_bool_values(manifest)

        # Serialize the cleaned manifest into JSON format
        json_manifest = json.dumps(cleaned_manifest)
        return json_manifest

    def _save_cluster_assignments_to_hdf5(self, hdf_handle, overwrite):
        """Save cluster assignments to HDF5 file."""
        # Check if column "cluster" is present in self.mass_features_dataframe
        if "cluster" in self.mass_spectra_collection.mass_features_dataframe.columns:
            group_name = "cluster_assignments"
            cluster_assignments = self.mass_spectra_collection.mass_features_dataframe[
                ["cluster"]
            ].copy()

            # Check if group exists and handle overwrite logic
            if group_name in hdf_handle:
                if not overwrite:
                    return
                del hdf_handle[group_name]

            grp = hdf_handle.create_group(group_name)

            # Save the index, converting strings to bytes.
            # Avoid Index.astype(str).values under pandas 3 string/CoW semantics;
            # build a plain numpy bytes array instead.
            index_bytes = np.asarray(
                [str(x).encode("utf-8") for x in cluster_assignments.index],
                dtype="S",
            )
            grp.create_dataset("index", data=index_bytes)

            # Save the "cluster" column
            grp.create_dataset(
                "cluster", data=cluster_assignments["cluster"].to_numpy()
            )

    def _save_feature_group_labels_to_hdf5(self, hdf_handle, overwrite):
        """Save cluster-indexed feature-group labels to the collection HDF5."""
        from corems.mass_spectra.calc.feature_grouping import GROUP_COLUMNS

        labels = getattr(self.mass_spectra_collection, "feature_group_dataframe", None)
        if labels is None or len(labels) == 0:
            return

        group_name = "feature_group_labels"
        if group_name in hdf_handle:
            if not overwrite:
                return
            del hdf_handle[group_name]

        grp = hdf_handle.create_group(group_name)
        index_vals = np.asarray(
            [int(x) for x in labels.index],
            dtype=np.int64,
        )
        grp.create_dataset("cluster", data=index_vals)

        for col in GROUP_COLUMNS:
            if col not in labels.columns:
                continue
            series = labels[col]
            if col in ("feature_group_id", "mono_cluster_id"):
                # Nullable ints → float with NaN for missing
                data = series.astype("Float64").to_numpy(dtype=float)
                grp.create_dataset(col, data=data)
            else:
                # Object / string columns
                encoded = np.asarray(
                    [
                        (
                            b""
                            if v is None
                            or (isinstance(v, float) and np.isnan(v))
                            or (hasattr(pd, "isna") and pd.isna(v))
                            else str(v).encode("utf-8")
                        )
                        for v in series.tolist()
                    ],
                    dtype="S",
                )
                grp.create_dataset(col, data=encoded)

    def _build_cluster_mf_map(self):
        """Build a mapping of which mass features should be saved for each sample.

        This uses the same logic as process_consensus_features to determine which
        mass features were loaded and should be updated in HDF5 files.

        Returns
        -------
        dict
            Dictionary mapping sample_id to list of tuples (mf_id, cluster_id).
            Only includes samples that have loaded representative features.
            Returns empty dict if no clusters exist.

        Notes
        -----
        This follows the DRY principle by using the same get_sample_mf_map_for_representatives
        method used by process_consensus_features and ReadSavedLCMSCollection.
        """
        # Check if clusters exist
        if (
            "cluster"
            not in self.mass_spectra_collection.mass_features_dataframe.columns
        ):
            return {}

        # Check if cluster_summary_dataframe exists (needed by get_sample_mf_map_for_representatives)
        if (
            not hasattr(self.mass_spectra_collection, "cluster_summary_dataframe")
            or self.mass_spectra_collection.cluster_summary_dataframe is None
        ):
            return {}

        # Use the same DRY helper method that process_consensus_features uses
        # This ensures consistency across the codebase
        cluster_mf_map = (
            self.mass_spectra_collection.get_sample_mf_map_for_representatives(
                include_cluster_id=True
            )
        )

        return cluster_mf_map

    def _update_raw_file_locations_in_hdf5(self):
        """Update raw file locations in each LCMS object's HDF5 file.

        This method updates the 'original_file_location' attribute in each LCMS object's
        HDF5 file to reflect the new raw file location after files have been relocated.
        """
        for lcms_obj in self.mass_spectra_collection:
            # Get the HDF5 file path for this LCMS object
            hdf5_path = lcms_obj.file_location.with_suffix(".hdf5")

            if hdf5_path.exists():
                with h5py.File(hdf5_path, "a") as hdf_handle:
                    # Update the original_file_location attribute
                    if "original_file_location" in hdf_handle.attrs:
                        hdf_handle.attrs["original_file_location"] = str(
                            lcms_obj.raw_file_location
                        )
                    # If the attribute does not exist, create it
                    else:
                        hdf_handle.attrs.create(
                            "original_file_location", str(lcms_obj.raw_file_location)
                        )

    def _save_induced_mass_features_to_hdf5(self, overwrite):
        """Save induced mass features to the collection HDF5 file.

        Induced mass features are gap-filled features that only exist at the collection level.
        They are saved with full detail (all attributes and datasets) in the collection HDF5 file
        and distributed to individual LCMS objects when the collection is loaded.

        The induced mass features are stored in the collection's induced_mass_features_dataframe
        and are regenerated as LCMSMassFeature objects for saving.

        Parameters
        ----------
        overwrite : bool
            If True, overwrites existing induced mass features group. If False, skips if group exists.
        """
        # Check if we have any induced mass features to save
        if (
            self.mass_spectra_collection.induced_mass_features_dataframe is None
            or self.mass_spectra_collection.induced_mass_features_dataframe.empty
        ):
            return

        # Open the collection HDF5 file to save induced mass features
        with h5py.File(self.out_file_path.with_suffix(".hdf5"), "a") as hdf_handle:
            group_name = "induced_mass_features"

            # Check if group exists and handle overwrite logic
            if group_name in hdf_handle:
                if not overwrite:
                    return
                del hdf_handle[group_name]

            # Create top-level group for induced mass features
            imf_group = hdf_handle.create_group(group_name)

            # Get the induced mass features dataframe
            induced_df = self.mass_spectra_collection.induced_mass_features_dataframe

            # Get unique sample IDs from the dataframe
            sample_ids = induced_df["sample_id"].unique()

            # Iterate through each sample and save its induced mass features
            for sample_id in sample_ids:
                # Filter dataframe to this sample
                sample_df = induced_df[induced_df["sample_id"] == sample_id].copy()

                if sample_df.empty:
                    continue

                # Regenerate mass features from the dataframe
                regenerated_features = self._regenerate_mass_features_from_sample_df(
                    sample_df, sample_id
                )

                if not regenerated_features:
                    continue

                # Create a subgroup for this sample's induced mass features
                sample_group = imf_group.create_group(str(sample_id))

                # Use the static helper method from LCMSExport to save the mass features
                LCMSExport._save_mass_features_dict_to_hdf5(
                    regenerated_features, sample_group, overwrite=overwrite
                )

    def _save_induced_eics_to_hdf5(self, overwrite):
        """Save EICs for induced mass features to the collection HDF5 file.

        Induced mass features are gap-filled features created during process_consensus_features.
        Their associated EICs need to be saved at the collection level so they can be reloaded.

        The induced mass features are identified from the collection's induced_mass_features_dataframe,
        and their EICs are retrieved from the individual LCMS objects.

        Parameters
        ----------
        overwrite : bool
            If True, overwrites existing induced EICs group. If False, skips if group exists.
        """
        # Check if we have any induced mass features to save
        if (
            self.mass_spectra_collection.induced_mass_features_dataframe is None
            or self.mass_spectra_collection.induced_mass_features_dataframe.empty
        ):
            return

        # Open the collection HDF5 file to save induced EICs
        with h5py.File(self.out_file_path.with_suffix(".hdf5"), "a") as hdf_handle:
            group_name = "induced_eics"

            # Check if group exists and handle overwrite logic
            if group_name in hdf_handle:
                if not overwrite:
                    return
                del hdf_handle[group_name]

            # Create top-level group for induced EICs
            induced_eics_group = hdf_handle.create_group(group_name)

            # Get the induced mass features dataframe
            induced_df = self.mass_spectra_collection.induced_mass_features_dataframe

            # Get unique sample IDs from the dataframe
            sample_ids = induced_df["sample_id"].unique()

            # Iterate through each sample and save EICs for its induced mass features
            for sample_id in sample_ids:
                lcms_obj = self.mass_spectra_collection[sample_id]

                # Filter dataframe to this sample
                sample_df = induced_df[induced_df["sample_id"] == sample_id].copy()

                if sample_df.empty:
                    continue

                # Collect EICs for induced mass features using _eic_mz from dataframe
                induced_eics = {}
                for _, row in sample_df.iterrows():
                    # Get the EIC m/z from the dataframe
                    eic_mz = row.get("_eic_mz")

                    if eic_mz is not None and pd.notna(eic_mz):
                        # Try to get the EIC from the LCMS object
                        if (
                            hasattr(lcms_obj, "eics")
                            and lcms_obj.eics
                            and eic_mz in lcms_obj.eics
                        ):
                            induced_eics[eic_mz] = lcms_obj.eics[eic_mz]

                if not induced_eics:
                    continue

                # Create a subgroup for this sample's induced EICs
                sample_group = induced_eics_group.create_group(str(sample_id))

                # Use the static helper method from LCMSExport to save the EICs
                LCMSExport._save_eics_dict_to_hdf5(
                    induced_eics, sample_group, overwrite
                )

    def _regenerate_mass_features_from_sample_df(self, sample_df, sample_id):
        """Regenerate induced mass features from a sample-specific dataframe.

        This method creates LCMSMassFeature objects from rows in the induced_mass_features_dataframe
        for a specific sample. The regenerated features are used for saving to HDF5.

        Parameters
        ----------
        sample_df : pd.DataFrame
            DataFrame containing induced mass features for a specific sample.
        sample_id : int
            The sample ID (index in the collection).

        Returns
        -------
        dict
            Dictionary of regenerated LCMSMassFeature objects keyed by feature ID.
        """
        from corems.chroma_peak.factory.chroma_peak_classes import LCMSMassFeature

        if sample_df.empty:
            return {}

        # Get the corresponding LCMS object for proper parent reference
        lcms_obj = self.mass_spectra_collection[sample_id]

        # Regenerate mass features from the dataframe
        regenerated_features = {}

        for _, row in sample_df.iterrows():
            # Extract the original ID from mf_id (format: c{cluster}_{index}_i)
            # This is the ID used in lcms_obj.induced_mass_features dict
            original_id = row["mf_id"]

            # Create a new LCMSMassFeature with proper parent reference
            # Note: dataframe uses 'scan_time' but __init__ parameter is 'retention_time'
            mass_feature = LCMSMassFeature(
                lcms_parent=lcms_obj,
                mz=row["mz"],
                retention_time=row["scan_time"],  # Column is 'scan_time' in dataframe
                intensity=row["intensity"],
                apex_scan=int(row["apex_scan"]),
                persistence=row.get("persistence", None)
                if "persistence" in row
                else None,
                id=original_id,  # Use the original string ID from gap-filling
            )

            # Set additional attributes dynamically from dataframe columns
            # Skip columns already handled in __init__ or structural metadata
            skip_cols = {
                "sample_id",
                "mf_id",
                "mz",
                "scan_time",
                "scan_time_aligned",
                "intensity",
                "apex_scan",
                "persistence",
            }

            # Iterate through all columns and set via property setters
            for col_name in row.index:
                if col_name in skip_cols:
                    continue
                value = row[col_name]
                try:
                    if pd.isna(value):
                        continue
                except (TypeError, ValueError):
                    pass  # value is array-like; not NA, proceed

                # Set via property (public interface handles private attributes)
                # Don't save empty lists
                if isinstance(value, list) and len(value) == 0:
                    continue
                try:
                    setattr(mass_feature, col_name, value)
                except (AttributeError, TypeError):
                    pass  # Skip attributes that don't exist or can't be set

            # Set cluster_index if present
            if "cluster" in row and pd.notna(row["cluster"]):
                mass_feature.cluster_index = int(row["cluster"])

            regenerated_features[mass_feature.id] = mass_feature

        return regenerated_features

    def _save_lcms_objects_to_hdf5(self, cluster_mf_map, overwrite):
        """Save updated mass features for each LCMS object.

        This method implements a "selective update" strategy for mass features:
        - For mass features specified in cluster_mf_map (loaded representatives), we selectively
          update them by deleting their old entries and re-saving with new attributes.
        - Non-cluster features (not loaded) are never touched/overwritten.

        Note: EICs are NOT saved here. Induced feature EICs are saved at the collection level.

        Parameters
        ----------
        cluster_mf_map : dict
            Dictionary mapping sample_id to list of tuples (mf_id, cluster_id).
            This explicitly defines which mass features should be updated.
        overwrite : bool
            If True, allows overwriting of existing data. If False, skips if data exists.
        """
        for sample_id, lcms_obj in enumerate(self.mass_spectra_collection):
            hdf5_path = lcms_obj.file_location.with_suffix(".hdf5")

            if not hdf5_path.exists():
                # If HDF5 doesn't exist, we can't do selective update, raise error
                raise FileNotFoundError(
                    f"HDF5 file for LCMS object {lcms_obj.sample_name} not found at {hdf5_path}"
                )

            # Check if this sample has any loaded features in the map
            if sample_id not in cluster_mf_map or not cluster_mf_map[sample_id]:
                # Nothing loaded for this sample, nothing to update
                continue

            # Extract mf_ids from the map (cluster_mf_map contains tuples of (mf_id, cluster_id))
            mf_ids_to_update = [
                mf_id for mf_id, cluster_id in cluster_mf_map[sample_id]
            ]

            # Perform selective update of mass features
            self._selective_update_mass_features(
                lcms_obj, hdf5_path, mf_ids_to_update, overwrite
            )

            # Save any new mass spectra that were added during processing
            self._save_new_mass_spectra(lcms_obj, hdf5_path, overwrite)

    def _save_new_mass_spectra(self, lcms_obj, hdf5_path, overwrite):
        """Save new mass spectra that were added during processing.

        This method checks what mass spectra are in lcms_obj._ms and saves any
        that aren't already in the HDF5 file's mass_spectra group. Uses the
        existing add_mass_spectrum_to_hdf5 method for consistency with original
        export logic.

        Parameters
        ----------
        lcms_obj : LCMSBase
            The LCMS object with potentially new mass spectra.
        hdf5_path : Path
            Path to the HDF5 file.
        overwrite : bool
            If True, allows overwriting existing spectra.
        """
        # Check if there are any mass spectra to save
        if not hasattr(lcms_obj, "_ms") or not lcms_obj._ms:
            return

        # Create an LCMS exporter instance for this LCMS object
        # This gives us access to add_mass_spectrum_to_hdf5 method inherited from HighResMassSpecExport
        # Turn hdf5_path into str without suffix for LCMSExport
        hdf5_path_str = str(hdf5_path.with_suffix(""))
        exporter = LCMSExport(out_file_path=hdf5_path_str, mass_spectra=lcms_obj)

        # Open HDF5 file and check existing mass spectra
        with h5py.File(hdf5_path, "a") as hdf_handle:
            # Create mass_spectra group if it doesn't exist
            if "mass_spectra" not in hdf_handle:
                ms_group = hdf_handle.create_group("mass_spectra")
                existing_scan_numbers = set()
            else:
                ms_group = hdf_handle["mass_spectra"]
                existing_scan_numbers = set(int(k) for k in ms_group.keys())

            # Find new mass spectra (in _ms but not in HDF5)
            new_scan_numbers = set(lcms_obj._ms.keys()) - existing_scan_numbers

            if not new_scan_numbers:
                return

            # Save new mass spectra using existing add_mass_spectrum_to_hdf5 method
            export_profile = lcms_obj.parameters.lc_ms.export_profile_spectra
            for scan_number in new_scan_numbers:
                mass_spec = lcms_obj._ms[scan_number]
                scan_group_name = str(scan_number)

                # Delete existing group if overwrite is True
                if scan_group_name in ms_group and overwrite:
                    del ms_group[scan_group_name]
                elif scan_group_name in ms_group:
                    continue

                # Use the existing method from HighResMassSpecExport
                exporter.add_mass_spectrum_to_hdf5(
                    hdf_handle=hdf_handle,
                    mass_spectrum=mass_spec,
                    group_key=scan_group_name,
                    mass_spectra_group=ms_group,
                    export_raw=export_profile,
                )

    def _selective_update_mass_features(
        self, lcms_obj, hdf5_path, mf_ids_to_update, overwrite
    ):
        """Selectively update mass features in HDF5 file.

        This method deletes only the mass features specified in mf_ids_to_update,
        then re-saves them with their potentially updated attributes. Non-cluster features
        in the HDF5 file are left untouched.

        Parameters
        ----------
        lcms_obj : LCMSBase
            The LCMS object with mass features to update.
        hdf5_path : Path
            Path to the HDF5 file.
        mf_ids_to_update : list of int
            List of mass feature IDs that should be updated. This explicitly defines
            which features were loaded and should be saved.
        overwrite : bool
            If True, allows overwriting. If False, skips if group exists.
        """
        if not mf_ids_to_update:
            return

        # Open HDF5 file and delete specified feature IDs, then re-save
        with h5py.File(hdf5_path, "a") as hdf_handle:
            if "mass_features" not in hdf_handle:
                return

            mf_group = hdf_handle["mass_features"]

            # Delete features that are being updated
            for feature_id in mf_ids_to_update:
                feature_id_str = str(feature_id)
                if feature_id_str in mf_group:
                    del mf_group[feature_id_str]

            # Re-save updated features (only those that exist in mass_features dict)
            updated_features = {
                mf.id: mf
                for mf in lcms_obj.mass_features.values()
                if mf.id in mf_ids_to_update
            }

            if updated_features:
                LCMSExport._save_mass_features_dict_to_hdf5(
                    updated_features, mf_group, overwrite=overwrite
                )
