#!/usr/bin/env python3
import argparse
import logging
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

from annotate_MGassembly_protein_phylogeny import output_paths, positive_int, read_protein_fasta, write_fasta


logging.basicConfig(level=logging.INFO, format='[%(asctime)s] %(levelname)s: %(message)s', stream=sys.stderr)
logger = logging.getLogger(__name__)


def run_alignment(
    input_proteins: str,
    output_dir: str,
    reference_proteins: str = None,
    output_basename: str = None,
    threads: int = 1,
    trim_mode: str = "automated1",
):
    """Align a single homologous protein family and trim poorly aligned columns."""
    input_path = Path(input_proteins).resolve()
    records = read_protein_fasta(input_path)
    inputs = [input_path]
    logger.info("Identified proteins: %d", len(records))
    if reference_proteins is not None:
        reference_path = Path(reference_proteins).resolve()
        references = read_protein_fasta(reference_path)
        duplicates = records.keys() & references.keys()
        if duplicates:
            raise ValueError(f"Identifiers shared by identified and reference proteins: {sorted(duplicates)}")
        records.update(references)
        inputs.append(reference_path)
        logger.info("Reference proteins: %d", len(references))
    else:
        logger.info("No reference FASTA supplied; aligning identified proteins only.")
    if len(records) < 3:
        raise ValueError("At least three total proteins are required for phylogenetic reconstruction.")
    if threads < 1:
        raise ValueError("Threads must be at least 1.")
    if trim_mode not in ("automated1", "gappyout", "strict", "strictplus", "nogaps"):
        raise ValueError(f"Unsupported trimAl mode: {trim_mode}")

    combined, alignment, filtered, mafft_log, trimal_log = output_paths(
        output_dir, output_basename if output_basename is not None else input_path.stem,
        (".combined.faa", ".aligned.faa", ".filtered.faa", ".mafft.log", ".trimal.log"),
        inputs,
    )
    with tempfile.TemporaryDirectory(prefix=".protein_alignment_", dir=combined.parent) as temp_dir:
        work = Path(temp_dir)
        combined_tmp = work / combined.name
        alignment_tmp = work / alignment.name
        filtered_tmp = work / filtered.name
        write_fasta(records, combined_tmp)
        cmd = ["mafft", "--amino", "--auto", "--inputorder", "--thread", str(threads), str(combined_tmp)]
        logger.info("Executing command: %s", shlex.join(cmd))
        with alignment_tmp.open("w") as out_handle, mafft_log.open("w") as err_handle:
            subprocess.run(cmd, check=True, text=True, stdout=out_handle, stderr=err_handle)

        aligned_records = read_protein_fasta(alignment_tmp, aligned=True)
        if aligned_records.keys() != records.keys() or any(
            sequence.replace("-", "") != records[identifier]
            for identifier, sequence in aligned_records.items()
        ):
            raise ValueError("MAFFT changed the sequence identifiers or amino acid content.")
        cmd = [
            "trimal", "-in", str(alignment_tmp), "-out", str(filtered_tmp),
            "-fasta", "-keepheader", "-keepseqs", f"-{trim_mode}",
        ]
        logger.info("Executing command: %s", shlex.join(cmd))
        with trimal_log.open("w") as log_handle:
            subprocess.run(cmd, check=True, text=True, stdout=log_handle, stderr=subprocess.STDOUT)

        filtered_records = read_protein_fasta(filtered_tmp, aligned=True)
        if filtered_records.keys() != records.keys():
            raise ValueError("trimAl changed the sequence identifiers or removed sequences.")
        original_length = len(next(iter(aligned_records.values())))
        filtered_length = len(next(iter(filtered_records.values())))
        if filtered_length > original_length:
            raise ValueError("trimAl output is longer than the original alignment.")
        for source, target in ((combined_tmp, combined), (alignment_tmp, alignment), (filtered_tmp, filtered)):
            source.replace(target)
    logger.info("Retained %d/%d alignment columns for %d proteins.", filtered_length, original_length, len(records))
    logger.info("Filtered alignment: %s", filtered)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Align homologous proteins with MAFFT and filter columns with trimAl (tools must be in PATH)."
    )
    parser.add_argument("--input-proteins", required=True, help="FASTA of identified proteins from one protein family.")
    parser.add_argument("--reference-proteins", help="Optional reference protein FASTA; omit for identified proteins only.")
    parser.add_argument("--output-dir", required=True, help="Directory for FASTA outputs and tool logs.")
    parser.add_argument("--output-basename", help="Output filename prefix (default: identified FASTA stem).")
    parser.add_argument("--threads", type=positive_int, default=1, help="MAFFT threads (default: 1); trimAl is serial.")
    parser.add_argument(
        "--trim-mode", choices=("automated1", "gappyout", "strict", "strictplus", "nogaps"),
        default="automated1", help="trimAl column filtering method (default: automated1).",
    )
    return parser


def main():
    args = build_parser().parse_args()
    try:
        run_alignment(**vars(args))
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        logger.error("Protein alignment failed: %s. Check the MAFFT/trimAl logs in the output directory.", error)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
