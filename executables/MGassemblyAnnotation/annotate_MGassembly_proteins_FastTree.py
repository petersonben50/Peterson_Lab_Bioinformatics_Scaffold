#!/usr/bin/env python3
import argparse
import logging
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile

from annotate_MGassembly_protein_phylogeny import output_paths, positive_int, read_protein_fasta, write_fasta


logging.basicConfig(level=logging.INFO, format='[%(asctime)s] %(levelname)s: %(message)s', stream=sys.stderr)
logger = logging.getLogger(__name__)


def run_fasttree(
    input_alignment: str,
    output_dir: str,
    output_basename: str = None,
    threads: int = 1,
    model: str = "LG",
    no_gamma: bool = False,
):
    """Infer an unrooted protein tree from an aligned FASTA."""
    input_path = Path(input_alignment).resolve()
    records = read_protein_fasta(input_path, aligned=True)
    if len(records) < 3:
        raise ValueError("At least three aligned proteins are required.")
    if threads < 1:
        raise ValueError("Threads must be at least 1.")
    if model not in ("LG", "WAG", "JTT"):
        raise ValueError(f"Unsupported protein substitution model: {model}")
    tree, log = output_paths(
        output_dir, output_basename if output_basename is not None else input_path.stem,
        (".tree.nwk", ".fasttree.log"), [input_path],
    )
    with tempfile.TemporaryDirectory(prefix=".protein_tree_", dir=tree.parent) as temp_dir:
        work = Path(temp_dir)
        normalized_alignment = work / "alignment.faa"
        tree_tmp = work / tree.name
        write_fasta(records, normalized_alignment)
        cmd = ["FastTreeMP" if threads > 1 else "FastTree"]
        if model != "JTT":
            cmd.append(f"-{model.lower()}")
        if not no_gamma:
            cmd.append("-gamma")
        cmd.append(str(normalized_alignment))
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(threads)
        logger.info("Executing command (OMP_NUM_THREADS=%d): %s", threads, shlex.join(cmd))
        with tree_tmp.open("w") as out_handle, log.open("w") as err_handle:
            subprocess.run(cmd, check=True, text=True, stdout=out_handle, stderr=err_handle, env=env)
        newick = tree_tmp.read_text(encoding="utf-8").strip()
        tips = re.findall(r"(?:\(|,)\s*([^():,;\s]+):", newick)
        if not newick.startswith("(") or not newick.endswith(";") or (
            len(tips) != len(records) or set(tips) != records.keys()
        ):
            raise ValueError("FastTree did not produce a Newick tree containing every input identifier.")
        tree_tmp.replace(tree)
    logger.info("Tree for %d proteins: %s", len(records), tree)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Infer an unrooted protein tree with FastTree (expects FastTree/FastTreeMP in PATH)."
    )
    parser.add_argument("--input-alignment", required=True, help="Filtered protein alignment in FASTA format.")
    parser.add_argument("--output-dir", required=True, help="Directory for the Newick tree and FastTree log.")
    parser.add_argument("--output-basename", help="Output filename prefix (default: alignment FASTA stem).")
    parser.add_argument(
        "--threads", type=positive_int, default=1,
        help="Use FastTree for 1 thread or FastTreeMP with OMP_NUM_THREADS for >1 (default: 1).",
    )
    parser.add_argument("--model", choices=("LG", "WAG", "JTT"), default="LG", help="Protein model (default: LG).")
    parser.add_argument(
        "--no-gamma", action="store_true",
        help="Keep CAT branch lengths/likelihoods instead of rescaling with Gamma20.",
    )
    return parser


def main():
    args = build_parser().parse_args()
    try:
        run_fasttree(**vars(args))
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        logger.error("Protein tree inference failed: %s. Check the FastTree log in the output directory.", error)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
