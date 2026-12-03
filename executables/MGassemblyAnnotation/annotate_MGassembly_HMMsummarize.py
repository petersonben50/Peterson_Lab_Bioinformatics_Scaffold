#!/usr/bin/env python3
"""
Concatenate hmmsearch hits from many (metagenome, HMM) searches into a single
TSV, optionally joined to per-ORF read coverage.

Intended to follow annotate_MGassembly_HMMsearch.py (run with --keep-domtblout)
across a set of metagenomes and HMMs. One row is written per (ORF, HMM) hit
reported in the hmmsearch --tblout file. Domain-level detail (number of
reported domains, fraction of the HMM covered) is taken from the matching
--domtblout file. Coverage columns come from the ORF_coverage tables written by
summarize_ORF_coverage_by_samtools.py; they are "NA" if no --coverage table is
given for a metagenome or an ORF is missing from it.

The hmm_cutoff_type / hmm_cutoff columns are derived from the HMM header with
the same TC -> GA -> NC -> E-value rule as --cut-auto in
annotate_MGassembly_HMMsearch.py, so pass the same --fallback-evalue.

Output columns:
  orf_id              ORF identifier (matches the .faa header)
  metagenome          metagenome the ORF was predicted from
  contig              contig the ORF sits on
  orf_start/orf_end   1-based inclusive nucleotide coordinates on the contig
  orf_strand          + or -
  orf_length_nt       ORF length in nucleotides (from the coverage table)
  orf_length_aa       ORF length in amino acids (hmmsearch tlen)
  hmm                 HMM identifier (profile file stem)
  hmm_model_name      NAME field from the HMM header
  hmm_length          model length (LENG)
  hmm_cutoff_type     TC / GA / NC / evalue - threshold applied in hmmsearch
  hmm_cutoff          threshold value (bit score, or E-value for "evalue")
  score               full-sequence bit score
  evalue              full-sequence E-value
  bias                full-sequence bias correction
  best_domain_score   bit score of the best single domain
  best_domain_evalue  independent E-value of the best single domain
  n_domains           number of domains reported in the domtblout
  hmm_coverage        fraction of HMM positions covered by the union of the
                      reported domain alignments
  best_hit_for_orf    TRUE if this is the highest-scoring HMM hit for the ORF
                      (useful when e.g. bacterial and archaeal models of the
                      same ribosomal protein both hit an ORF)
  mean_depth          mean read depth over the ORF
  read_count          reads overlapping the ORF
"""
import argparse
import csv
import logging
import os
import sys

from hmm_cutoffs import parse_hmm_header, select_cutoff

logging.basicConfig(level=logging.INFO, format="[%(asctime)s] %(levelname)s: %(message)s", stream=sys.stderr)
logger = logging.getLogger(__name__)

OUTPUT_COLUMNS = [
    "orf_id", "metagenome", "contig", "orf_start", "orf_end", "orf_strand",
    "orf_length_nt", "orf_length_aa",
    "hmm", "hmm_model_name", "hmm_length", "hmm_cutoff_type", "hmm_cutoff",
    "score", "evalue", "bias", "best_domain_score", "best_domain_evalue",
    "n_domains", "hmm_coverage", "best_hit_for_orf",
    "mean_depth", "read_count",
]

NA = "NA"


def _data_lines(path):
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            if line.strip() and not line.startswith("#"):
                yield line


def parse_tblout(tblout_path: str) -> dict:
    """Return {target_id: {score, evalue, bias, best_domain_score, best_domain_evalue}}."""
    hits = {}
    for line in _data_lines(tblout_path):
        fields = line.split()
        if len(fields) < 18:
            logger.warning(f"Skipping malformed tblout line in {tblout_path}: {line.rstrip()}")
            continue
        target = fields[0]
        if target in hits:
            logger.warning(f"Duplicate target {target} in {tblout_path}; keeping first.")
            continue
        hits[target] = {
            "evalue": fields[4],
            "score": fields[5],
            "bias": fields[6],
            "best_domain_evalue": fields[7],
            "best_domain_score": fields[8],
        }
    return hits


def parse_domtblout(domtblout_path: str) -> dict:
    """
    Return {target_id: {orf_length_aa, n_domains, hmm_coverage}} where
    hmm_coverage is the fraction of model positions covered by the union of
    the reported domain alignments.
    """
    per_target = {}
    for line in _data_lines(domtblout_path):
        fields = line.split()
        if len(fields) < 22:
            logger.warning(f"Skipping malformed domtblout line in {domtblout_path}: {line.rstrip()}")
            continue
        target = fields[0]
        try:
            tlen = int(fields[2])
            qlen = int(fields[5])
            hmm_from = int(fields[15])
            hmm_to = int(fields[16])
        except ValueError:
            logger.warning(f"Non-numeric field in domtblout line in {domtblout_path}: {line.rstrip()}")
            continue
        entry = per_target.setdefault(target, {"tlen": tlen, "qlen": qlen, "intervals": []})
        entry["intervals"].append((hmm_from, hmm_to))

    summary = {}
    for target, entry in per_target.items():
        covered = _union_length(entry["intervals"])
        qlen = entry["qlen"]
        summary[target] = {
            "orf_length_aa": str(entry["tlen"]),
            "n_domains": str(len(entry["intervals"])),
            "hmm_coverage": f"{covered / qlen:.4f}" if qlen > 0 else NA,
        }
    return summary


def _union_length(intervals) -> int:
    total = 0
    current_start = current_end = None
    for start, end in sorted(intervals):
        if current_end is None or start > current_end + 1:
            if current_end is not None:
                total += current_end - current_start + 1
            current_start, current_end = start, end
        else:
            current_end = max(current_end, end)
    if current_end is not None:
        total += current_end - current_start + 1
    return total


def parse_coverage_table(coverage_path: str) -> dict:
    """Return {orf_id: row dict} from a MGassembly ORF_coverage TSV."""
    required = {"orf_id", "contig", "start", "end", "strand", "length", "mean_depth", "read_count"}
    coverage = {}
    with open(coverage_path, "r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Coverage table {coverage_path} is missing columns: {sorted(missing)}")
        for row in reader:
            coverage[row["orf_id"]] = row
    return coverage


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Concatenate hmmsearch hits across metagenomes and HMMs into one TSV with ORF coverage.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument(
        "--hit", nargs=4, action="append", required=True,
        metavar=("METAGENOME", "HMM", "TBLOUT", "DOMTBLOUT"),
        help="One hmmsearch result set: metagenome ID, HMM ID, --tblout path, --domtblout path. Repeatable.",
    )
    parser.add_argument(
        "--hmm", nargs=2, action="append", required=True, metavar=("HMM", "HMM_FILE"),
        help="HMM ID and path to its profile file (for NAME/LENG/cutoff annotation). Repeatable.",
    )
    parser.add_argument(
        "--coverage", nargs=2, action="append", default=[], metavar=("METAGENOME", "COVERAGE_TSV"),
        help=(
            "Metagenome ID and path to its ORF coverage table "
            "(from summarize_ORF_coverage_by_samtools.py). Repeatable; optional. "
            "Metagenomes without a table get NA in the coverage columns."
        ),
    )
    parser.add_argument(
        "--fallback-evalue", type=float, default=1e-5,
        help="E-value used by hmmsearch for models lacking TC/GA/NC cutoffs (recorded in the output). Default: 1e-5",
    )
    parser.add_argument("--output", required=True, help="Output TSV path.")
    return parser


def main():
    args = build_parser().parse_args()

    hmm_info = {}
    for hmm_id, hmm_path in args.hmm:
        header = parse_hmm_header(hmm_path)
        cutoff = select_cutoff(header, args.fallback_evalue)
        hmm_info[hmm_id] = {
            "hmm_model_name": header["NAME"],
            "hmm_length": header.get("LENG", NA),
            "hmm_cutoff_type": cutoff.cutoff_type,
            "hmm_cutoff": f"{cutoff.value:g}",
        }

    coverage_by_mg = {}
    for metagenome, coverage_path in args.coverage:
        coverage_by_mg[metagenome] = parse_coverage_table(coverage_path)
        logger.info(f"{metagenome}: {len(coverage_by_mg[metagenome])} ORFs in coverage table")

    rows = []
    for metagenome, hmm_id, tblout_path, domtblout_path in args.hit:
        if hmm_id not in hmm_info:
            raise ValueError(f"HMM '{hmm_id}' from --hit has no matching --hmm entry.")

        seq_hits = parse_tblout(tblout_path)
        dom_hits = parse_domtblout(domtblout_path)
        coverage = coverage_by_mg.get(metagenome)
        logger.info(f"{metagenome} x {hmm_id}: {len(seq_hits)} hits")

        missing_cov = 0
        for orf_id, hit in seq_hits.items():
            dom = dom_hits.get(orf_id, {})
            cov = coverage.get(orf_id) if coverage is not None else None
            if cov is None and coverage is not None:
                missing_cov += 1
            rows.append({
                "orf_id": orf_id,
                "metagenome": metagenome,
                "contig": cov["contig"] if cov else NA,
                "orf_start": cov["start"] if cov else NA,
                "orf_end": cov["end"] if cov else NA,
                "orf_strand": cov["strand"] if cov else NA,
                "orf_length_nt": cov["length"] if cov else NA,
                "orf_length_aa": dom.get("orf_length_aa", NA),
                "hmm": hmm_id,
                **hmm_info[hmm_id],
                "score": hit["score"],
                "evalue": hit["evalue"],
                "bias": hit["bias"],
                "best_domain_score": hit["best_domain_score"],
                "best_domain_evalue": hit["best_domain_evalue"],
                "n_domains": dom.get("n_domains", "0"),
                "hmm_coverage": dom.get("hmm_coverage", NA),
                "best_hit_for_orf": "FALSE",
                "mean_depth": cov["mean_depth"] if cov else NA,
                "read_count": cov["read_count"] if cov else NA,
            })
        if missing_cov:
            logger.warning(f"{metagenome} x {hmm_id}: {missing_cov} hit ORFs absent from coverage table")

    # Flag the top-scoring HMM for each ORF (ties all flagged TRUE).
    best_score = {}
    for row in rows:
        key = (row["metagenome"], row["orf_id"])
        score = float(row["score"])
        best_score[key] = max(score, best_score.get(key, float("-inf")))
    for row in rows:
        key = (row["metagenome"], row["orf_id"])
        if float(row["score"]) == best_score[key]:
            row["best_hit_for_orf"] = "TRUE"

    rows.sort(key=lambda r: (r["metagenome"], r["hmm"], -float(r["score"]), r["orf_id"]))

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    logger.info(f"Wrote {len(rows)} hit rows to {args.output}")


if __name__ == "__main__":
    main()
