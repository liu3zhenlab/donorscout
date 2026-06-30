import argparse

from donorscout.pipeline import (
    DonorScoutPipeline
)

from donorscout.utils import (
    setup_logging
)

def build_parser():

    parser = argparse.ArgumentParser(
        prog="donorscout",
        description=(
            "Identify CRISPR donor "
            "DNA insertion sites"
        )
    )

    parser.add_argument(
        "--grna",
        required=True,
        help="Guide RNA sequence"
    )

    parser.add_argument(
        "--donor",
        required=True,
        help="Donor DNA FASTA"
    )

    parser.add_argument(
        "--genome",
        required=True,
        help="Reference genome FASTA"
    )

    parser.add_argument(
        "--read1",
        required=True,
        help="Illumina read 1"
    )

    parser.add_argument(
        "--read2",
        required=True,
        help="Illumina read 2"
    )

    parser.add_argument(
        "--exclude",
        help="Excluded BED regions"
    )

    parser.add_argument(
        "--prefix",
        required=True,
        help="Output prefix"
    )

    parser.add_argument(
        "--threads",
        type=int,
        default=8
    )

    return parser



def main():
    setup_logging()
    parser = build_parser()
    args = parser.parse_args()
    pipeline = DonorScoutPipeline(args)
    pipeline.run()

if __name__ == "__main__":
    main()
