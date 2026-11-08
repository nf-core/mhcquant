#!/usr/bin/env python

# Written by Julia Graf and released under MIT license.

import os
import json
import pandas as pd
import numpy as np
from pyopenms import AASequence, ControlledVocabulary, File, TransformationXMLFile
from argparse import ArgumentParser
import re
from collections import Counter
import logging

# Setup logging
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")

# Setup argument parser
parser = ArgumentParser(description='Extract relevant information for the MultiQC report from the TSV file.')
parser.add_argument(
    "--input",
    required=True,
    nargs=1,
    help="The tsv file returned by the OPENMS_TEXTEXPORTER process."
)

parser.add_argument(
    "--out_prefix",
    required=True,
    nargs=1,
    help="The prefix for the output TSV files."
)

parser.add_argument(
    "--quantify",
    action='store_true',
    help="Whether quantification is enabled or not."
)

parser.add_argument(
    "--trafoxml",
    nargs='*',
    default=[],
    help="Optional per-run trafoXML files from RT alignment, used to plot aligned residuals."
)

parser.add_argument(
    "--frag_mass_err",
    nargs='*',
    default=[],
    help="Optional per-run fragment mass error files from IDMassAccuracy, one value per line."
)


def comma_separated_list(value):
    return value.split(',')


parser.add_argument(
    "--columns",
    default=None,
    type=comma_separated_list,
    nargs=1,
    help="A comma-separated list of columns to keep."
)


def parse_multiTSV(file_path):
    """Parse the multi-TSV file output of the TEXTEXPORTER process in quantification mode

    Args:
        file_path (str): The file location of the multi-TSV

    Returns:
        DataFrame: Contains all relevant information for further processing
    """
    peptide_rows = []
    consensus_rows = []
    unassigned_peptide_rows = []

    with open(file_path, 'r') as file:
        for line in file:
            if line.startswith("PEPTIDE"):
                peptide_rows.append(line.strip().split('\t')[1:])
            elif line.startswith("CONSENSUS"):
                consensus_rows.append(line.strip().split('\t')[1:])
            elif line.startswith("UNASSIGNEDPEPTIDE"):
                unassigned_peptide_rows.append(line.strip().split('\t')[1:])
            # Extract the header information for all TSV files
            elif line.startswith("#PEPTIDE"):
                peptide_cols = line.strip().split('\t')[1:]
            elif line.startswith("#CONSENSUS"):
                consensus_cols = line.strip().split('\t')[1:]
            elif line.startswith("#UNASSIGNEDPEPTIDE"):
                unassigned_peptide_cols = line.strip().split('\t')[1:]

    peptide_df = pd.DataFrame(peptide_rows, columns=peptide_cols)
    consensus_df = pd.DataFrame(consensus_rows, columns=consensus_cols)
    # Concatenate CONSENSUS and PEPTIDE columns
    df = pd.concat([peptide_df, consensus_df], axis=1)
    # Add an additional PSM column
    unassigned_peptide_df = pd.DataFrame(unassigned_peptide_rows, columns=unassigned_peptide_cols)
    psm = unassigned_peptide_df.loc[:, "sequence"].value_counts()
    df["psm"] = df["sequence"].map(psm)
    return df

def strip_modifications(seq_with_mods: str) -> str:
    try:
        aa_seq = AASequence.fromString(seq_with_mods)
        return aa_seq.toUnmodifiedString()
    except Exception as e:
        logging.warning(f"Could not parse sequence {seq_with_mods}: {e}")
        return seq_with_mods

def multi_tsv_not_empty(file_path):
    """A populated multi-TSV (quant) export has PEPTIDE/CONSENSUS data rows (no leading #)."""
    with open(file_path) as f:
        for line in f:
            if line.startswith('PEPTIDE\t') or line.startswith('CONSENSUS\t'):
                return True
    return False


def tukey_box_stats(values, whisker_iqr=1.5):
    """Box statistics whose whiskers end at the most extreme value within `whisker_iqr` IQRs of the box."""
    q1, median, q3 = np.percentile(values, [25, 50, 75])
    lower_fence = q1 - whisker_iqr * (q3 - q1)
    upper_fence = q3 + whisker_iqr * (q3 - q1)
    return {
        "min": float(values[values >= lower_fence].min()),
        "q1": float(q1),
        "median": float(median),
        "q3": float(q3),
        "max": float(values[values <= upper_fence].max()),
    }


def write_denovo_precision_coverage(data, sample, path, n_points=100):
    """Casanovo precision-coverage curve with the reported PSMs as ground truth.

    PSMs are ranked by Casanovo peptide score; precision is the share of de novo peptides equal to the
    database peptide among the top-ranked PSMs, coverage the share of reported PSMs ranked so far.
    """
    ranked = data.sort_values("casanovo_score", ascending=False, kind="mergesort")
    matches = ranked["denovo_match"].astype(float).to_numpy()
    if matches.size == 0:
        return
    precision = np.cumsum(matches) / np.arange(1, matches.size + 1)
    coverage = np.arange(1, matches.size + 1) / matches.size
    keep = np.unique(np.linspace(0, matches.size - 1, min(n_points, matches.size)).astype(int))
    curve = {float(f"{coverage[i]:.4g}"): float(f"{precision[i]:.4g}") for i in keep}
    with open(path, "w") as f:
        json.dump({"id": "denovo_precision_coverage", "data": {sample: curve}}, f, indent=4)


def write_box_stats(values, sample, plot_id, path):
    """Write Tukey box statistics as MultiQC custom content JSON.

    MultiQC draws whiskers at the data min/max unless every outlier is plotted as a point, so
    box plots receive precomputed statistics instead of raw values.
    """
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return
    stats = {k: float(f"{v:.6g}") for k, v in tukey_box_stats(values).items()}
    with open(path, "w") as f:
        json.dump({"id": plot_id, "data": {sample: stats}}, f, indent=4)


def decode_cv_columns(data):
    """Rename PSI-MS accession columns (e.g. MS:1002252) to their term names (e.g. Comet:xcorr)"""
    cv = ControlledVocabulary()
    cv.loadFromOBO("PSI-MS", File.find("CV/psi-ms.obo", []))
    data.rename(columns={col: cv.getTerm(col).name for col in data.columns if cv.exists(col)}, inplace=True)


def format_usi(data):
    """Use the original run name (without .mzML) in USIs"""
    data["USI"] = data["USI"].fillna("").astype(str).str.replace(r"\.mzML(?=:(?:scan|index|nativeId):)", "", regex=True, flags=re.IGNORECASE)


def process_file(file, prefix, quantify, keep_cols):
    """Extract all the relevant information and write it to a TSV file for the MultiQC report

       Args:
           file (str): The file location of the TSV file
           prefix (str): The prefix for all the output files
           quantify (bool): Whether quantification mode is enabled
           keep_cols (list): Set of columns to keep from the original set of columns
       """
    if quantify and multi_tsv_not_empty(file):
        data = parse_multiTSV(file)
        n_psms = np.sum(data["psm"])
    else:
        data = pd.read_csv(file, sep='\t')
        # Remove the special character '#' from the first column name
        data.rename(columns={data.columns[0]: data.columns[0].replace('#', '')}, inplace=True)
        n_psms = 0

    decode_cv_columns(data)
    if "USI" in data.columns:
        format_usi(data)

    # Check if all required columns are present in the DataFrame
    required_columns = ['sequence', 'accessions', 'mz', 'rt', 'score', 'Comet:xcorr']
    missing_columns = set(required_columns) - set(data.columns)
    if data.shape[0] > 0:  # If the DataFrame is not empty
        if missing_columns:
            raise ValueError(f"The following required columns are missing: {missing_columns}")
    else:
        with open(f"{prefix}_general_stats.csv", "w") as f:
            f.write(f"Sample,# Peptides,# Modified Peptides,# Proteins,# PSMs\n")
            f.write(f"{prefix},0,0,0,0\n")
        data.to_csv(f"{prefix}.tsv", sep='\t', index=False)
        return

    # Remove modification information from the sequence column
    data["peptidoform"] = data["sequence"]
    data["sequence"] = data["sequence"].apply(strip_modifications)

    # ---------------------------------
    # Length distribution plot
    # ---------------------------------

    seq_length = data["sequence"].apply(lambda seq: len(seq))
    seq_length = dict(Counter(seq_length))
    with open(f"{prefix}_peptide_length.csv", "w") as f:
        for length, count in seq_length.items():
            f.write(f"{length},{count / len(data.index)}\n")

    # ---------------------------------
    # General statistics
    # ---------------------------------

    n_peptides = len(set(data["sequence"]))
    n_modified_peptides = sum(1 for s in set(data["peptidoform"]) if '(' in s)
    # Split the accession codes and count each protein accession individually
    n_proteins = len(set([protein for entry in data["accessions"] for protein in entry.split(';')]))
    with open(f"{prefix}_general_stats.csv", "w") as f:
        f.write(f"Sample,# Peptides,# Modified Peptides,# Proteins,# PSMs\n")
        f.write(f"{prefix},{n_peptides},{n_modified_peptides},{n_proteins},{n_psms}\n")

    # ---------------------------------
    # Histograms
    # ---------------------------------

    # Rename IM column to ion_mobility for readability
    if "IM" in data.columns:
        data.rename(columns={"IM": "ion_mobility"}, inplace=True)

    histograms = [[data["mz"].astype(float), f"{prefix}_histogram_mz.csv"],
                  [data["rt"].astype(float), f"{prefix}_histogram_rt.csv"],
                  [data["score"].astype(float), f"{prefix}_histogram_scores.csv"]]

    for values, title in histograms:
        hist, bin_edges = np.histogram(values, bins='auto')
        with open(title, "w") as f:
            for i in range(len(bin_edges) - 1):
                bin_midpoint = (bin_edges[i] + bin_edges[i + 1]) / 2
                f.write(f'{bin_midpoint},{hist[i]}\n')

    # Generate ion mobility histogram if IM data is available (e.g., timsTOF)
    if "ion_mobility" in data.columns:
        im_values = data["ion_mobility"].astype(float)
        hist, bin_edges = np.histogram(im_values, bins='auto')
        with open(f"{prefix}_histogram_im.csv", "w") as f:
            for i in range(len(bin_edges) - 1):
                bin_midpoint = (bin_edges[i] + bin_edges[i + 1]) / 2
                f.write(f'{bin_midpoint},{hist[i]}\n')

    # ---------------------------------
    # Box plots
    # ---------------------------------
    write_box_stats(data["Comet:xcorr"], prefix, "scores_plot_xcorr", f"{prefix}_xcorr_scores.json")
    if 'intensity_cf' in data.columns:
        with np.errstate(divide='ignore'):
            log_intensity = np.log2(data["intensity_cf"].astype(float))
        write_box_stats(log_intensity, prefix, "peptide_intensity_plot", f"{prefix}_peptide_intensity.json")

    # DeepLC RT calibration: prediction error (observed - predicted RT, best model) as
    # percent of the gradient (rt_diff_best / max observed RT * 100). Normalizing makes the
    # box comparable across gradients/LC setups. Only emitted when deeplc was run.
    if 'rt_diff_best' in data.columns and 'observed_retention_time_best' in data.columns:
        gradient = data["observed_retention_time_best"].astype(float).max()
        if gradient > 0:
            write_box_stats(data["rt_diff_best"].astype(float) / gradient * 100, prefix,
                            "deeplc_rt_calibration", f"{prefix}_deeplc_rt_diff.json")

    if {'casanovo_score', 'denovo_match'}.issubset(data.columns):
        write_denovo_precision_coverage(data, prefix, f"{prefix}_denovo_precision_coverage.json")

    # Add a column with unique protein accessions next to accessions
    data.insert(data.columns.get_loc('accessions') + 1, 'unique_accessions',
                data['accessions'].map(lambda x: ';'.join(dict.fromkeys(x.split(';')))))

    # Filter the columns down to a user-defined subset of columns
    if keep_cols:
        missing_columns = set(keep_cols) - set(data.columns)
        if missing_columns:
            logging.warning(f"The following columns do not exist in the DataFrame: {missing_columns}")
            keep_cols = [col for col in keep_cols if col not in missing_columns]
        # Retain columns matching rt_*, mz_*, intensity_*, and charge_*
        regex_patterns = [r'^rt_', r'^mz_', r'^intensity_', r'^charge_']
        for pattern in regex_patterns:
            keep_cols.extend([col for col in data.columns if re.match(pattern, col)])
        # Always include unique_accessions next to accessions
        if 'accessions' in keep_cols and 'unique_accessions' not in keep_cols:
            idx = keep_cols.index('accessions') + 1
            keep_cols.insert(idx, 'unique_accessions')
        # Remove duplicates while retaining order
        keep_cols = list(dict.fromkeys(keep_cols))
        data = data.loc[:, keep_cols]

    # Round all floating point values to 5 decimal places to ensure nf-test checksum stability is guaranteed
    float_cols = data.select_dtypes(include=['float']).columns
    data.loc[:, float_cols] = data.loc[:, float_cols].round(5)

    data.to_csv(f"{prefix}.tsv", sep='\t', index=False)


def write_aligned_residuals(trafoxml_paths):
    """Write per-run aligned residual box statistics for the MultiQC box plot.

    For each trafoXML, the residual of a landmark pair is `to - apply(from)`: the deviation
    of the reference RT from the fitted transformation, normalized to percent of the gradient
    (max reference RT) so boxes are comparable across runs and LC setups.
    """
    for path in trafoxml_paths:
        td = TransformationXMLFile().load(path, True)
        points = td.getDataPoints()
        gradient = max((pt.second for pt in points), default=0)
        if gradient <= 0:
            continue
        run = os.path.splitext(os.path.basename(path))[0]
        residuals = [(pt.second - td.apply(pt.first)) / gradient * 100 for pt in points]
        write_box_stats(residuals, run, "aligned_residuals", f"{run}_aligned_residuals.json")


def write_frag_mass_err(frag_mass_err_paths):
    """Write per-run fragment mass error box statistics for the MultiQC box plot."""
    for path in frag_mass_err_paths:
        run = os.path.basename(path).removesuffix("_frag_mass_err.tsv")
        errors = pd.read_csv(path, header=None).iloc[:, 0] if os.path.getsize(path) else []
        write_box_stats(errors, run, "mass_error", f"{run}_frag_mass_err.json")


def main():
    args = parser.parse_args()
    if args.columns:
        cols = args.columns[0]
    else:
        cols = None
    process_file(args.input[0],
                 args.out_prefix[0],
                 args.quantify,
                 cols)
    if args.trafoxml:
        write_aligned_residuals(args.trafoxml)
    if args.frag_mass_err:
        write_frag_mass_err(args.frag_mass_err)


if __name__ == '__main__':
    main()
