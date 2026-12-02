#!/usr/bin/env python3
"""
Summarize mean read depth over each predicted ORF from a sorted, indexed BAM.

Reads a (pyrodigal/prodigal-style) GFF of gene coordinates, converts it to a
BED file, runs `samtools bedcov` against the BAM, and writes a TSV with one
row per ORF giving the summed per-base depth, the ORF length, the mean depth
(summed depth / length), and the number of overlapping read alignments.

The ORF identifier is taken from the GFF `ID=` attribute, which for pyrodigal
output matches the corresponding protein header in the .faa file
(e.g. `ASBP005A_0000001_1`).

By default `samtools bedcov` skips alignments flagged UNMAP, SECONDARY,
QCFAIL or DUP; a minimum mapping quality can be applied with --min-mapq.
"""
import argparse
import logging
import os
import subprocess
import sys
import tempfile

# --- Setup Logging ---
logging.basicConfig(level=logging.INFO, format='[%(asctime)s] %(levelname)s: %(message)s', stream=sys.stderr)
logger = logging.getLogger(__name__)


def parse_gff_attribute(attributes: str, key: str):
    """Return the value of `key` from a GFF column-9 attribute string, or None."""
    for field in attributes.strip().strip(";").split(";"):
        field = field.strip()
        if not field:
            continue
        k, sep, v = field.partition("=")
        if sep and k.strip() == key:
            return v.strip()
    return None


def gff_to_bed(gff_path: str, bed_handle, feature_type: str = "CDS"):
    """
    Write a 6-column BED (chrom, start, end, name, score, strand) for every
    feature of `feature_type` in the GFF. GFF coordinates are 1-based,
    inclusive; BED coordinates are 0-based, half-open.

    Returns the number of features written.
    """
    n_written = 0
    seen_ids = set()
    with open(gff_path) as gff:
        for line_num, line in enumerate(gff, start=1):
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                logger.warning(f"Skipping malformed GFF line {line_num} (fewer than 9 columns).")
                continue
            seqid, _source, ftype, start, end, _score, strand, _phase, attrs = cols[:9]
            if feature_type and ftype != feature_type:
                continue
            orf_id = parse_gff_attribute(attrs, "ID")
            if orf_id is None:
                logger.error(f"GFF line {line_num} has no ID attribute: {line.rstrip()}")
                sys.exit(1)
            if orf_id in seen_ids:
                logger.error(f"Duplicate ORF ID '{orf_id}' in GFF (line {line_num}).")
                sys.exit(1)
            seen_ids.add(orf_id)
            start_i, end_i = int(start), int(end)
            if start_i < 1 or end_i < start_i:
                logger.error(f"Invalid coordinates on GFF line {line_num}: start={start}, end={end}")
                sys.exit(1)
            bed_handle.write(f"{seqid}\t{start_i - 1}\t{end_i}\t{orf_id}\t.\t{strand}\n")
            n_written += 1
    return n_written


def run_bedcov(bed_path: str, bam_path: str, min_mapq: int):
    """Run `samtools bedcov -c` and return its stdout as a string."""
    cmd = ["samtools", "bedcov", "-c", "-Q", str(min_mapq), bed_path, bam_path]
    logger.info(f"Executing samtools command: {' '.join(cmd)}")
    try:
        result = subprocess.run(cmd, check=True, text=True, capture_output=True)
    except subprocess.CalledProcessError as e:
        logger.error(f"samtools bedcov failed with exit code {e.returncode}")
        logger.error(f"Command: {e.cmd}")
        if e.stderr:
            logger.error(f"stderr:\n{e.stderr}")
        sys.exit(e.returncode)
    except FileNotFoundError:
        logger.error("Error: 'samtools' command not found. "
                     "Ensure samtools is installed and in your PATH within the container.")
        sys.exit(1)
    if result.stderr:
        logger.info(f"samtools stderr:\n{result.stderr.rstrip()}")
    return result.stdout


def write_coverage_table(bedcov_output: str, output_path: str, expected_rows: int):
    """
    Parse bedcov output (input BED columns + summed depth + read count) and
    write the final TSV. Returns the number of rows written.
    """
    header = ["orf_id", "contig", "start", "end", "strand", "length",
              "summed_depth", "mean_depth", "read_count"]
    n_rows = 0
    with open(output_path, "w") as out:
        out.write("\t".join(header) + "\n")
        for line in bedcov_output.splitlines():
            if not line.strip():
                continue
            cols = line.split("\t")
            if len(cols) < 8:
                logger.error(f"Unexpected samtools bedcov output line: {line}")
                sys.exit(1)
            contig, bed_start, bed_end, orf_id, _score, strand = cols[:6]
            summed_depth = int(float(cols[-2]))
            read_count = int(cols[-1])
            start_1based = int(bed_start) + 1
            end_1based = int(bed_end)
            length = end_1based - start_1based + 1
            mean_depth = summed_depth / length
            out.write("\t".join([
                orf_id, contig, str(start_1based), str(end_1based), strand,
                str(length), str(summed_depth), f"{mean_depth:.4f}", str(read_count),
            ]) + "\n")
            n_rows += 1
    if n_rows != expected_rows:
        logger.error(f"Row count mismatch: {expected_rows} ORFs in GFF but "
                     f"{n_rows} rows returned by samtools bedcov.")
        sys.exit(1)
    return n_rows


def summarize_orf_coverage(gff_path: str, bam_path: str, output_path: str,
                           min_mapq: int = 0, feature_type: str = "CDS"):
    for path, label in ((gff_path, "GFF"), (bam_path, "BAM")):
        if not os.path.isfile(path):
            logger.error(f"Error: {label} file does not exist: {path}")
            sys.exit(1)
    if not (os.path.isfile(bam_path + ".bai") or
            os.path.isfile(os.path.splitext(bam_path)[0] + ".bai")):
        logger.error(f"Error: BAM index (.bai) not found for {bam_path}. "
                     "Run `samtools index` on the sorted BAM first.")
        sys.exit(1)

    output_dir = os.path.dirname(os.path.abspath(output_path))
    os.makedirs(output_dir, exist_ok=True)

    with tempfile.NamedTemporaryFile("w", suffix=".bed", dir=output_dir, delete=False) as bed:
        bed_path = bed.name
        try:
            n_orfs = gff_to_bed(gff_path, bed, feature_type=feature_type)
        except ValueError as e:
            logger.error(f"Error parsing GFF coordinates: {e}")
            os.unlink(bed_path)
            sys.exit(1)
    logger.info(f"Wrote {n_orfs} ORF regions from {gff_path} to temporary BED {bed_path}")
    if n_orfs == 0:
        logger.error(f"No '{feature_type}' features found in {gff_path}.")
        os.unlink(bed_path)
        sys.exit(1)

    try:
        bedcov_output = run_bedcov(bed_path, bam_path, min_mapq)
    finally:
        os.unlink(bed_path)

    n_rows = write_coverage_table(bedcov_output, output_path, expected_rows=n_orfs)
    logger.info(f"Wrote coverage for {n_rows} ORFs to {output_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Summarize mean read depth over each ORF in a GFF using samtools bedcov.",
        formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument(
        "--gff",
        type=str,
        required=True,
        help="Path to GFF of ORF coordinates (e.g. pyrodigal output). Required.\n"
             "Example: --gff assemblyID.gff"
    )
    parser.add_argument(
        "--bam",
        type=str,
        required=True,
        help="Path to sorted, indexed BAM of reads mapped to the same assembly. Required.\n"
             "Example: --bam metagenomeID_to_assemblyID_bowtie2.bam"
    )
    parser.add_argument(
        "--output",
        type=str,
        required=True,
        help="Path to output TSV. Required.\n"
             "Columns: orf_id, contig, start, end, strand, length, summed_depth,\n"
             "mean_depth, read_count (start/end are 1-based, inclusive).\n"
             "Example: --output metagenomeID_ORF_coverage.tsv"
    )
    parser.add_argument(
        "--min-mapq",
        type=int,
        default=0,
        help="Minimum mapping quality for an alignment to be counted (samtools bedcov -Q).\n"
             "Default: 0"
    )
    parser.add_argument(
        "--feature-type",
        type=str,
        default="CDS",
        help="GFF feature type (column 3) to summarize. Default: CDS"
    )

    args = parser.parse_args()
    summarize_orf_coverage(
        gff_path=args.gff,
        bam_path=args.bam,
        output_path=args.output,
        min_mapq=args.min_mapq,
        feature_type=args.feature_type,
    )


if __name__ == "__main__":
    main()
