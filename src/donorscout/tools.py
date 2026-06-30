"""
tools.py

Wrappers for external bioinformatics programs used by DonorScout.

Author: DonorScout Development Team
"""

from __future__ import annotations

import logging
import shutil
import subprocess
from abc import ABC, abstractmethod
from pathlib import Path
from typing import List, Optional


class ToolError(RuntimeError):
    """Raised when an external tool fails."""


class ToolRunner(ABC):
    """
    Base class for running external command-line tools.
    """

    executable: str = ""

    def __init__(self, threads: int = 8):
        self.threads = threads

    @classmethod
    def check_exists(cls) -> None:
        """
        Verify the executable exists.
        """

        if shutil.which(cls.executable) is None:
            raise ToolError(
                f"Cannot find executable '{cls.executable}'. "
                "Please install it and ensure it is on your PATH."
            )

    @staticmethod
    def ensure_directory(directory: Path) -> None:
        directory.mkdir(parents=True, exist_ok=True)

    @staticmethod
    def file_exists(filename: Path) -> bool:
        return filename.exists() and filename.stat().st_size > 0

    def run(
        self,
        command: List[str],
        logfile: Optional[Path] = None,
    ) -> None:
        """
        Execute a command.
        """

        logging.info(" ".join(command))

        result = subprocess.run(
            command,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )

        if logfile is not None:
            with open(logfile, "w") as out:
                out.write(result.stdout)
                out.write("\n")
                out.write(result.stderr)

        if result.returncode != 0:
            raise ToolError(result.stderr)

    @classmethod
    def version(cls) -> str:
        """
        Return tool version.
        """

        try:
            result = subprocess.run(
                [cls.executable, "--version"],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )

            text = result.stdout.strip()

            if text == "":
                text = result.stderr.strip()

            return text

        except Exception:
            return "Unknown"

    @abstractmethod
    def build_command(self):
        """Return command list."""
        raise NotImplementedError


# ------------------------------------------------------
# fastp
# ------------------------------------------------------

class FastpRunner(ToolRunner):

    executable = "fastp"

    def build_command(
        self,
        read1: Path,
        read2: Path,
        output_dir: Path,
    ) -> List[str]:

        self.ensure_directory(output_dir)

        r1 = output_dir / "R1.trim.fastq.gz"
        r2 = output_dir / "R2.trim.fastq.gz"

        html = output_dir / "fastp.html"
        json = output_dir / "fastp.json"

        return [
            self.executable,
            "-i", str(read1),
            "-I", str(read2),
            "-o", str(r1),
            "-O", str(r2),
            "-h", str(html),
            "-j", str(json),
            "-w", str(self.threads),
        ]

    def run_fastp(
        self,
        read1: Path,
        read2: Path,
        output_dir: Path,
    ) -> tuple[Path, Path]:

        command = self.build_command(
            read1,
            read2,
            output_dir,
        )

        self.run(command)

        return (
            output_dir / "R1.trim.fastq.gz",
            output_dir / "R2.trim.fastq.gz",
        )


# ------------------------------------------------------
# SPAdes
# ------------------------------------------------------

class SpadesRunner(ToolRunner):

    executable = "spades.py"

    def build_command(
        self,
        read1: Path,
        read2: Path,
        output_dir: Path,
    ) -> List[str]:

        self.ensure_directory(output_dir)

        return [
            self.executable,
            "-1", str(read1),
            "-2", str(read2),
            "-t", str(self.threads),
            "-o", str(output_dir),
        ]

    def run_spades(
        self,
        read1: Path,
        read2: Path,
        output_dir: Path,
    ) -> Path:

        command = self.build_command(
            read1,
            read2,
            output_dir,
        )

        self.run(command)

        contigs = output_dir / "contigs.fasta"

        if not self.file_exists(contigs):
            raise ToolError(
                "SPAdes completed but contigs.fasta was not found."
            )

        return contigs


# ------------------------------------------------------
# BLAST
# ------------------------------------------------------

class BlastRunner(ToolRunner):

    executable = "blastn"

    def make_database(
        self,
        fasta: Path,
    ) -> None:

        command = [
            "makeblastdb",
            "-dbtype",
            "nucl",
            "-in",
            str(fasta),
        ]

        self.run(command)

    def blast(
        self,
        query: Path,
        database: Path,
        outfile: Path,
    ) -> Path:

        command = [
            self.executable,
            "-query",
            str(query),
            "-db",
            str(database),
            "-outfmt",
            "6",
            "-out",
            str(outfile),
        ]

        self.run(command)

        return outfile

    def build_command(self):
        return []


# ------------------------------------------------------
# Minimap2
# ------------------------------------------------------

class MinimapRunner(ToolRunner):

    executable = "minimap2"

    def align(
        self,
        reference: Path,
        query: Path,
        outfile: Path,
    ) -> Path:

        command = [
            self.executable,
            "-x",
            "asm5",
            str(reference),
            str(query),
        ]

        with open(outfile, "w") as out:

            subprocess.run(
                command,
                stdout=out,
                check=True,
                text=True,
            )

        return outfile

    def build_command(self):
        return []

