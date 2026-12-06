"""Create a small synthetic BAM for the repository example."""

import argparse
from pathlib import Path

import pysam


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bam", type=Path, help="New, coordinate-sorted BAM path")
    args = parser.parse_args()
    if args.bam.exists():
        parser.error(f"Output already exists: {args.bam}")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chrToy", "LN": 1000}]}
    with pysam.AlignmentFile(str(args.bam), "wb", header=header) as bam:
        read = pysam.AlignedSegment(bam.header)
        read.query_name = "toy_junction"
        read.query_sequence = "A" * 80
        read.query_qualities = pysam.qualitystring_to_array("I" * 80)
        read.flag = 0
        read.reference_id = 0
        read.reference_start = 60
        read.mapping_quality = 60
        read.cigarstring = "40M100N40M"
        bam.write(read)
    pysam.index(str(args.bam))


if __name__ == "__main__":
    main()
