#!/usr/bin/env python
"""Add Casanovo de novo agreement features to the PSMs of an idXML file for Percolator."""

import argparse
import difflib
import logging
import re
from pathlib import Path

import pyopenms as oms

FEATURES = ["casanovo_score", "denovo_match", "denovo_similarity", "denovo_matched_aa_score"]
FEATURE_GROUP = "casanovo"

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--idxml", required=True, help="idXML file with the PSMs of one or more runs")
    parser.add_argument("--mztab", required=True, nargs="+", help="Casanovo mzTab files, one per run, named <run>.mztab")
    parser.add_argument("--feature_names", required=True, help="TSV with the feature names of the input idXML")
    parser.add_argument("--output", required=True, help="Output idXML file")
    parser.add_argument("--feature_names_output", required=True, help="Output TSV with the added feature names")
    return parser.parse_args()


def plain_sequence(sequence):
    """Unmodified sequence with I and L treated as the same residue"""
    return re.sub(r"[^A-Z]", "", re.sub(r"\[[^\]]*\]", "", sequence)).replace("I", "L")


def read_mztab(path):
    """Best Casanovo prediction per native spectrum ID: (sequence, peptide score, residue scores)"""
    predictions = {}
    header = None
    with open(path) as handle:
        for line in handle:
            if line.startswith("PSH"):
                header = line.rstrip("\n").split("\t")
            elif line.startswith("PSM"):
                row = dict(zip(header, line.rstrip("\n").split("\t")))
                native_id = row["spectra_ref"].split(":", 1)[1]
                score = float(row["search_engine_score[1]"])
                if native_id in predictions and predictions[native_id][1] >= score:
                    continue
                residue_scores = [float(value) for value in row["opt_global_aa_scores"].split(",") if value]
                predictions[native_id] = (plain_sequence(row["sequence"]), score, residue_scores)
    return predictions


def levenshtein(a, b):
    previous = list(range(len(b) + 1))
    for i, char_a in enumerate(a, 1):
        current = [i]
        for j, char_b in enumerate(b, 1):
            current.append(min(previous[j] + 1, current[j - 1] + 1, previous[j - 1] + (char_a != char_b)))
        previous = current
    return previous[-1]


def agreement_features(db_sequence, prediction):
    if prediction is None:
        return dict.fromkeys(FEATURES, 0.0)
    denovo_sequence, score, residue_scores = prediction
    matcher = difflib.SequenceMatcher(None, db_sequence, denovo_sequence, autojunk=False)
    matched_positions = [b + k for _, b, size in matcher.get_matching_blocks() for k in range(size)]
    # Fall back to the peptide score per residue when Casanovo reports no residue score list
    if len(residue_scores) != len(denovo_sequence):
        residue_scores = [score] * len(denovo_sequence)
    longest = max(len(db_sequence), len(denovo_sequence))
    return {
        "casanovo_score": score,
        "denovo_match": float(db_sequence == denovo_sequence),
        "denovo_similarity": 1.0 - levenshtein(db_sequence, denovo_sequence) / longest,
        "denovo_matched_aa_score": sum(residue_scores[j] for j in matched_positions) / len(db_sequence),
    }


def run_names(protein_ids):
    return [Path(path).stem for path in protein_ids[0].getPrimaryMSRunPath()]


def main():
    args = parse_args()
    predictions = {Path(path).stem: read_mztab(path) for path in args.mztab}

    protein_ids, peptide_ids = [], oms.PeptideIdentificationList()
    oms.IdXMLFile().load(args.idxml, protein_ids, peptide_ids)
    runs = run_names(protein_ids)
    missing_runs = set(runs) - set(predictions)
    if missing_runs:
        raise ValueError(f"No Casanovo mzTab for runs: {sorted(missing_runs)}")

    n_hits = n_predicted = n_match = 0
    annotated_ids = oms.PeptideIdentificationList()
    for peptide_id in peptide_ids:
        merge_index = int(peptide_id.getMetaValue("id_merge_index")) if peptide_id.metaValueExists("id_merge_index") else 0
        prediction = predictions[runs[merge_index]].get(peptide_id.getSpectrumReference())
        hits = []
        for hit in peptide_id.getHits():
            features = agreement_features(plain_sequence(hit.getSequence().toUnmodifiedString()), prediction)
            for name, value in features.items():
                hit.setMetaValue(name, value)
            hits.append(hit)
            n_hits += 1
            n_predicted += prediction is not None
            n_match += features["denovo_match"] == 1.0
        peptide_id.setHits(hits)
        annotated_ids.push_back(peptide_id)

    oms.IdXMLFile().store(args.output, protein_ids, annotated_ids)
    feature_names = Path(args.feature_names).read_text()
    if feature_names and not feature_names.endswith("\n"):
        feature_names += "\n"
    feature_names += "".join(f"{FEATURE_GROUP}\t{name}\n" for name in FEATURES)
    Path(args.feature_names_output).write_text(feature_names)

    logging.info(f"{n_hits} PSMs, {n_predicted} with a Casanovo prediction, {n_match} where de novo equals the database peptide")


if __name__ == "__main__":
    main()
