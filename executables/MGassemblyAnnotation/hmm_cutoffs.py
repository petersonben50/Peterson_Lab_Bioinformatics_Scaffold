#!/usr/bin/env python3
"""
Helpers for reading HMMER3 profile headers and choosing a score threshold.

Shared by annotate_MGassembly_HMMsearch.py (to pick the hmmsearch flag) and
annotate_MGassembly_HMMsummarize.py (to report which threshold was applied).
Both live in this directory, so a plain `from hmm_cutoffs import ...` works
when either script is executed directly.

Threshold preference follows standard HMMER practice: use the model-defined
trusted cutoff (TC) when present, else the gathering cutoff (GA), else the
noise cutoff (NC). Only when a model carries none of these is a sequence
E-value cutoff used.
"""
from dataclasses import dataclass

# Order of preference for model-defined cutoffs.
CUTOFF_PRIORITY = ("TC", "GA", "NC")


@dataclass(frozen=True)
class HmmCutoff:
    cutoff_type: str      # "TC", "GA", "NC" or "evalue"
    value: float          # sequence-level bit score, or E-value for "evalue"
    hmmsearch_args: tuple  # argument(s) to pass to hmmsearch, e.g. ("--cut_tc",)


def parse_hmm_header(hmm_path: str) -> dict:
    """
    Return the header key/value pairs (NAME, ACC, LENG, TC, GA, NC, ...) of the
    first profile in an HMMER3 file. Reading stops at the start of the model
    matrix ("HMM " line) or the end-of-record marker ("//").
    """
    header = {}
    with open(hmm_path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("HMM ") or line.startswith("//"):
                break
            parts = line.rstrip("\n").split(None, 1)
            if len(parts) == 2:
                header[parts[0]] = parts[1].strip()
    if "NAME" not in header:
        raise ValueError(f"No NAME field found in HMM header: {hmm_path}")
    return header


def _sequence_score(cutoff_field: str) -> float:
    # Cutoff lines look like "TC    392.85 392.85;" -> (sequence, domain).
    return float(cutoff_field.rstrip(";").split()[0])


def select_cutoff(header: dict, fallback_evalue: float) -> HmmCutoff:
    """Choose the threshold to apply for a model given its parsed header."""
    for key in CUTOFF_PRIORITY:
        if key in header:
            return HmmCutoff(
                cutoff_type=key,
                value=_sequence_score(header[key]),
                hmmsearch_args=(f"--cut_{key.lower()}",),
            )
    return HmmCutoff(
        cutoff_type="evalue",
        value=float(fallback_evalue),
        hmmsearch_args=("-E", str(fallback_evalue)),
    )
