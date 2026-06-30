from dataclasses import dataclass

@dataclass
class PipelineConfig:
    """
    Global pipeline configuration.
    """

    threads: int = 8
    min_identity: float = 95.0
    min_donor_length: int = 100
    min_coverage: float = 0.1
    assembler: str = "spades"
    aligner: str = "minimap2"
    keep_temp: bool = False
    overwrite: bool = False
