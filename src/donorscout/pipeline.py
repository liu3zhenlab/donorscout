import logging
from pathlib import Path


class DonorScoutPipeline:

    def __init__(self, args):
        self.args = args
        self.outdir = Path(
            args.prefix
        )

        self.outdir.mkdir(
            exist_ok=True
        )

    def run(self):
        logging.info(
            "Starting DonorScout"
        )

        self.check_inputs()
        self.trim_reads()
        self.assemble()
        self.identify_donor_contigs()
        self.align_genome()
        self.detect_junctions()
        self.report()


    def check_inputs(self):
        logging.info(
            "Checking input files"
        )

    def trim_reads(self):
        logging.info(
            "[1/6] Read trimming"
        )


    def assemble(self):
        logging.info(
            "[2/6] Genome assembly"
        )


    def identify_donor_contigs(self):
        logging.info(
            "[3/6] Searching donor sequences"
        )


    def align_genome(self):
        logging.info(
            "[4/6] Aligning to genome"
        )


    def detect_junctions(self):
        logging.info(
            "[5/6] Detecting junctions"
        )


    def report(self):
        logging.info(
            "[6/6] Generating report"
        )

        logging.info(
            "DonorScout finished"
        )
