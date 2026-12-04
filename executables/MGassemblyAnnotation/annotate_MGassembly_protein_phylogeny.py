"""Shared FASTA validation for the protein phylogeny wrappers."""

import argparse
import os
from pathlib import Path


AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
PROTEIN_SYMBOLS = AMINO_ACIDS | frozenset("BZX-")


def read_protein_fasta(path: Path, aligned: bool = False) -> dict:
    """Read unique first-token IDs, normalizing proteins for alignment if needed."""
    records = {}
    identifier = None
    sequence_lines = []

    def store_record():
        if identifier is None:
            return
        sequence = "".join(sequence_lines).upper().replace(".", "-")
        if not aligned:
            sequence = sequence.replace("-", "")
            if sequence.endswith("*"):
                sequence = sequence[:-1]
        invalid = set(sequence) - PROTEIN_SYMBOLS
        if invalid:
            raise ValueError(
                f"{path}: {identifier}: unsupported protein symbols {sorted(invalid)}. "
                "Remove internal stops; encode unsupported residues (e.g. U/O) as X."
            )
        if not set(sequence) & AMINO_ACIDS:
            raise ValueError(f"{path}: {identifier}: sequence has no informative amino acids.")
        records[identifier] = sequence

    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                store_record()
                fields = line[1:].split()
                if not fields:
                    raise ValueError(f"{path}:{line_number}: empty FASTA identifier.")
                identifier = fields[0]
                if identifier in records:
                    raise ValueError(f"{path}: duplicate FASTA identifier: {identifier}")
                if any(char in identifier for char in "():,;[]'\""):
                    raise ValueError(
                        f"{path}: {identifier}: identifier contains Newick punctuation; "
                        "rename it using letters, numbers, underscores, dots or hyphens."
                    )
                sequence_lines = []
            elif identifier is None:
                raise ValueError(f"{path}:{line_number}: sequence before the first FASTA header.")
            else:
                sequence_lines.append("".join(line.split()))
        store_record()

    if not records:
        raise ValueError(f"{path}: FASTA file contains no sequences.")
    if aligned and len({len(sequence) for sequence in records.values()}) != 1:
        raise ValueError(f"{path}: alignment sequences must have equal lengths.")
    return records


def write_fasta(records: dict, path: Path):
    with path.open("w", encoding="utf-8") as handle:
        for identifier, sequence in records.items():
            handle.write(f">{identifier}\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start:start + 80] + "\n")


def output_paths(output_dir: str, basename: str, suffixes: tuple, inputs: list) -> list:
    """Construct output paths, rejecting paths that would overwrite an input."""
    if not basename or basename in (".", "..") or Path(basename).name != basename:
        raise ValueError("Output basename must be a non-empty filename, not a path.")
    directory = Path(output_dir).resolve()
    paths = [directory / f"{basename}{suffix}" for suffix in suffixes]
    for path in paths:
        for source in inputs:
            if path.resolve() == source.resolve() or (
                path.exists() and source.exists() and os.path.samefile(path, source)
            ):
                raise ValueError(f"Output would overwrite an input: {path}")
    directory.mkdir(parents=True, exist_ok=True)
    return paths


def positive_int(value: str) -> int:
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("Value must be at least 1.")
    return number
