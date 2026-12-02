#!/usr/bin/env python3
"""Filter an assembly by minimum contig length and rename contigs.

Contigs shorter than --min-length are dropped. Kept contigs are renamed to
<prefix>_<zero-padded index> (e.g. ASBP005A_000001), which uses only ASCII
letters, digits, and underscores so the output can be imported directly into
anvi'o. A tab-separated map from new to original headers is written alongside,
plus a short summary report. Sequences are written on a single line by default
(use --line-width to wrap them).

Uses only the Python standard library. Gzipped input is supported.
"""

import argparse
import gzip
import re
import sys

VALID_PREFIX = re.compile(r"^[A-Za-z0-9_]+$")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", required=True, help="Input FASTA (optionally gzipped).")
    parser.add_argument("--output-fasta", required=True, help="Filtered, renamed FASTA.")
    parser.add_argument("--output-map", required=True,
                        help="TSV mapping new_name, original_header, length.")
    parser.add_argument("--output-report", required=True, help="TSV summary of filtering.")
    parser.add_argument("--min-length", type=int, required=True,
                        help="Minimum contig length (bp) to keep.")
    parser.add_argument("--prefix", required=True, help="Prefix for new contig names.")
    parser.add_argument("--pad-width", type=int, default=7,
                        help="Zero-padding width for contig index (default: 7).")
    parser.add_argument("--line-width", type=int, default=0,
                        help="Wrap output sequences at this width; 0 writes each sequence "
                             "on a single line (default: 0).")
    args = parser.parse_args()

    if args.min_length < 1:
        parser.error("--min-length must be >= 1.")
    if not VALID_PREFIX.match(args.prefix):
        parser.error(f"--prefix '{args.prefix}' must contain only letters, digits, and underscores.")
    return args


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def read_fasta(handle):
    header = None
    chunks = []
    for line in handle:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(chunks)
            header = line[1:].strip()
            chunks = []
        else:
            if header is None:
                raise ValueError("Input does not look like FASTA: sequence found before first header.")
            chunks.append(line)
    if header is not None:
        yield header, "".join(chunks)


def write_sequence(handle, seq, width):
    if width <= 0:
        handle.write(seq + "\n")
        return
    for i in range(0, len(seq), width):
        handle.write(seq[i:i + width] + "\n")


def main():
    args = parse_args()

    total_contigs = total_bp = kept_contigs = kept_bp = 0

    with open_text(args.input) as fin, \
            open(args.output_fasta, "w") as fasta_out, \
            open(args.output_map, "w") as map_out:
        map_out.write("new_name\toriginal_header\tlength\n")
        for header, seq in read_fasta(fin):
            length = len(seq)
            total_contigs += 1
            total_bp += length
            if length < args.min_length:
                continue
            kept_contigs += 1
            kept_bp += length
            new_name = f"{args.prefix}_{kept_contigs:0{args.pad_width}d}"
            fasta_out.write(f">{new_name}\n")
            write_sequence(fasta_out, seq, args.line_width)
            map_out.write(f"{new_name}\t{header}\t{length}\n")

    if total_contigs == 0:
        sys.exit(f"Error: no sequences found in {args.input}.")

    with open(args.output_report, "w") as report:
        report.write("metric\tvalue\n")
        report.write(f"min_length\t{args.min_length}\n")
        report.write(f"input_contigs\t{total_contigs}\n")
        report.write(f"input_bp\t{total_bp}\n")
        report.write(f"kept_contigs\t{kept_contigs}\n")
        report.write(f"kept_bp\t{kept_bp}\n")
        report.write(f"removed_contigs\t{total_contigs - kept_contigs}\n")
        report.write(f"removed_bp\t{total_bp - kept_bp}\n")

    print(f"Kept {kept_contigs}/{total_contigs} contigs "
          f"({kept_bp}/{total_bp} bp) >= {args.min_length} bp.", file=sys.stderr)


if __name__ == "__main__":
    main()
