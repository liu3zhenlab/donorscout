REQUIRED_PROGRAMS = {
    "fastp": "fastp",
    "SPAdes": "spades.py",
    "BLAST": "blastn",
    "Minimap2": "minimap2",
    "Samtools": "samtools"
}


def check_dependencies():

    missing = []

    for name, executable in REQUIRED_PROGRAMS.items():

        if shutil.which(executable) is None:
            missing.append(
                f"{name} ({executable})"
            )


    if missing:

        logging.error(
            "Missing dependencies:"
        )

        for item in missing:
            logging.error(
                f"  - {item}"
            )

        sys.exit(1)


    logging.info(
        "All dependencies found"
    )
