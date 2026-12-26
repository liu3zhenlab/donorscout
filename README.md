# donorscout

Finds CRISPR donor-DNA insertions from Illumina paired-end reads.

| Step | Command | What it does |
|---|---|---|
| 1 | `trim` | Trims reads with fastp |
| 2 | `assemble` | Assembles them with SPAdes (`--isolate`) |
| 3 | `db`, `shared`, `contigs` | BLASTs contigs to the donor, then donor contigs to the reference |
| 4 | `guides` | Finds the guide RNA sites and the target region |
| 5 | `insertions`, `plot` | Places the insertions, calls each target, and draws homostack plots |
| 6 | `report` | Writes one HTML page per sample: the conclusion, the tables and the plots |

`donorscout run` does all of this and resumes where it stopped. Each step can also be used alone; see
`donorscout STEP --help`.

## Install

```bash
git clone https://github.com/liu3zhenlab/donorscout.git
cd donorscout
conda env create --solver libmamba -f environment.yml
conda activate donorscout
donorscout check
```

This installs everything: donorscout, Snakemake, fastp, SPAdes, BLAST, MUMmer 4 and R. `donorscout check` shows
the programs it uses. If you already have an environment named `donorscout`, add `-n OTHER_NAME`.

donorscout looks for programs in its own environment first and then on `PATH`. With `pip install .` alone
(Python 3.11 or later), the other programs must be on `PATH`.

## Run

```bash
donorscout run my_results --slurm \
  --ref ref.fasta \
  --donor donor.fasta \
  --grna gRNA.fasta \
  --r1 S1_1.fq.gz --r2 S1_2.fq.gz \
  --prefix S1 \
  --threads 16 --memory 64
```

`my_results` is the folder donorscout creates for this run's settings and results; choose any name. `S1` is the
sample name, used to name the files inside it.

- Add `--dry-run` to see the steps first. Without `--slurm` it runs on this machine (`--cores N`).
- The first run writes `config.yaml`, `samples.tsv` and `slurm/config.yaml` to the run folder. All
  thresholds are in `config.yaml`. Add rows to `samples.tsv` for more samples.
- `--partition` and `--account` are optional; without them, your SLURM defaults are used. Naming several
  partitions (`--partition A,B`) can shorten the wait.
- With `--slurm`, keep the command alive (for example in `tmux`) until it ends. It uses little CPU.

**Resume:** run `donorscout run my_results --slurm` again. Finished steps are kept, and a changed setting
re-runs only the steps that use it. So does a change in the code of a step (except in `common.py`). If it says the folder is locked, check that no other donorscout is
still running there, then use `donorscout run my_results --unlock`.

## Outputs

| File | Content |
|---|---|
| `07_report/S1.report.html` | The conclusion, the tables and the plots on one page. **Start here** |
| `05_summary/S1.summary.tsv` | How many insertions are on target, off target and unplaced |
| `05_summary/S1.loci.tsv` | One row per target: the insertion call |
| `05_summary/S1.offtargets.tsv` | One row per insertion joined to the genome away from every target |
| `05_summary/S1.unplaced.tsv` | Insertions on contigs that hold donor sequence but no genome sequence |
| `05_summary/S1.unmatched.fasta` | Parts of donor contigs that match neither donor nor reference |
| `05_summary/S1.donor_contigs.tsv` | One row per donor insertion on a contig |
| `06_plot/S1/S1.target1.pdf` | Reference target (guides in orange), whole contig and donor, stacked |
| `06_plot/S1/S1.offtarget1.pdf` | The same for an off-target site, with no guide marks and `flank` bp of genome |
| `04_grna/targets.tsv`, `guide_sites.tsv` | Target regions; every guide hit, including partial ones |
| `03_blast/donor_shared_with_ref.tsv` | Donor parts also found in the reference; ignored as evidence |
| `02_assembly/S1.fasta` | Contigs |
| `logs/` | One log per step |

The HTML report is one self-contained file: the plots are embedded in it, so it can be mailed or archived on
its own. It names the conclusion for each target, says what the off-target and unplaced counts mean, and
highlights the box when something needs a second look, such as an insertion whose two edges come from
different contigs. Set `zoom_flank` in `config.yaml` to add a zoomed plot (`06_plot/S1/S1.target1.zoom.pdf`,
contigs cut to the donor with that many bp beside it); it is off by default.

`call` in the loci table:

- `both_edges`: one left and one right edge. `replaced_start` to `replaced_end` is the reference sequence
  that is gone. `note` says if the edges are on different contigs; the insertion is then inferred.
- `one_edge`: only one side of the insertion was found.
- `several_edges`: contigs disagree about an edge, as with mixed or rearranged insertions.
- `not_found`: no donor-containing contig was placed at the target. This does not prove there is none.

The summary table counts the insertions in three groups, and names the contigs and locations of each:

- `on_target`: at least one breakpoint inside a target region.
- `off_target`: donor sequence joined to genome sequence away from every target. One row per insertion in
  the off-targets table, numbered `offtarget1`, `offtarget2` and so on, with `chrom`, `start` and `end`
  for the genomic stretch the off-target breakpoints lie in. Each is plotted like a target, but without
  guide marks. An insertion with one side at a target and the other elsewhere counts in both groups.
- `unplaced`: the contig holds donor sequence but no genome sequence above the thresholds, so the insertion
  has no position. These are in the unplaced table, and often mean extra donor copies.

`donor_junctions` in the contigs table lists places where the donor sequence jumps. `head_to_tail:3627>6` means
donor position 3627 is followed by 6: two copies in a row, or a circular copy. `none` means no jump was found.

`status` in the contigs table:

- `at_target`: every breakpoint found is inside a target region (guide sites plus `flank`).
- `elsewhere`: no breakpoint is in a target region.
- `mixed`: one side is in a target region and the other is not.
- `ambiguous`: a flank fits several places equally well; they are listed in `note`.
- `unplaced`: the contig has donor sequence but no reference match above the thresholds.

A breakpoint is the reference base next to the donor sequence. `left` and `right` follow the contig, not
the chromosome. Positions are 1-based. `cut` is the last base left of the expected SpCas9 cut, 3 bp from
an NGG PAM. If the PAM follows the reverse complement of a guide, `pam_strand` differs from `strand` and
`logs/guides.log` has a warning. If there is no NGG, `pam_strand` is NA and the cut is a guess.

## Test

```bash
pip install -e '.[test]'
pytest tests/test_modules.py    # module logic; seconds, no programs needed
pytest                          # everything
```

## Code

`src/donorscout/` has one module per step (`trim.py`, `assemble.py`, `blast.py`, `guides.py`, `insertions.py`,
`plot.py`, `report.py`), helpers in `common.py`, the program check in `check.py` and the command line in `cli.py`.
`workflow/Snakefile` only connects the steps. `homotools/` holds an unchanged copy of homostack from
[Homotools](https://github.com/liu3zhenlab/homotools).

## Bug report
The package was co-developed with Claude Code. Please report any bugs or suggestions on GitHub or by email to [Sanzhen Liu]([Sanzhen Liu](mailto:liu3zhen@ksu.edu).

## License
The package is distributed under MIT licence.

