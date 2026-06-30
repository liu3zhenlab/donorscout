import logging
import shutil
import subprocess
import sys


def setup_logging():

    logging.basicConfig(
        level=logging.INFO,
        format=(
            "%(asctime)s "
            "[%(levelname)s] "
            "%(message)s"
        )
    )


def check_program(program):

    if shutil.which(program) is None:

        logging.error(
            f"Required program not found: {program}"
        )

        sys.exit(1)


def run_command(command):

    logging.info(
        "Running: " + " ".join(command)
    )

    result = subprocess.run(
        command,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True
    )

    if result.returncode != 0:

        logging.error(result.stderr)

        raise RuntimeError(
            "Command failed"
        )

    return result.stdout

