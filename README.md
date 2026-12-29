# MUTADOCK

[![License: GPL v3](https://img.shields.io/badge/license-GPL--3.0-blue.svg)](LICENSE)
[![PyPI version](https://img.shields.io/pypi/v/mutadock.svg)](https://pypi.org/project/mutadock/)
[![Python](https://img.shields.io/pypi/pyversions/mutadock.svg)](https://pypi.org/project/mutadock/)
[![Docs](https://readthedocs.org/projects/mutadock/badge/?version=latest)](https://mutadock.readthedocs.io/en/latest/)

## Introduction

MUTADOCK is a comprehensive library for protein mutation studies and multi-receptor/multi-ligand docking. It integrates automated protein mutation via PyRosetta with an AutoDock Vina docking pipeline, enabling systematic exploration of how mutations affect receptor–ligand binding affinity.

Drive it from the command line, from Python, or from
[`md_gui`](#graphical-interface-md_gui) — a local browser interface that
builds the same commands for you, queues the runs and reads the results
back. It runs entirely on your own machine and needs no network.

### Key Features

**Automated Protein Mutation**
- Single-, double-, and triple-point mutation prediction using PyRosetta
- ΔΔG scoring to rank mutations by stability change
- Flexible substitution matrix support: built-in PAM250 and BLOSUM62, any matrix from the [NCBI BLAST FTP](https://ftp.ncbi.nih.gov/blast/matrices/) (downloaded automatically), or a custom file

**Docking Pipeline**
- Batch docking of N receptors × M ligands with AutoDock Vina
- Automatic receptor preparation via PDBFixer + meeko (`mk_receptor`)
- Ligand preparation via meeko + RDKit
- Accepts both `.pdb` and `.cif` receptor files

**Browser interface (`md_gui`)**
- Forms built from each command's own `--help`, so they cannot drift from the CLI
- Every tab shows the exact command before it runs, and warns when a run will take hours
- A job queue with a live log and a Cancel button that stops the whole process tree
- Sortable ΔΔG and docking tables, figures, poses and the HTML report
- Local-only and offline: loopback bind, token auth, no CDN, no telemetry

**Usability**
- Simple CLI for each workflow step
- Python API for scripting and integration into existing pipelines

### What's new

- **`md_gui`** — a local browser interface for every command, with a job
  queue, live logs and a results viewer. Offline and stdlib-only; it adds no
  dependencies.
- **ΔΔG runs are reproducible.** `--seed` (default `19`) pins Rosetta's RNG
  and the value is recorded in a `rosetta_seed` column, matching what docking
  has done since 2.2. Packing is stochastic enough to matter: on a test
  mutation, seed 19 and seed 7 differ by 1.2 REU.
- **PyRosetta installs with the conda environment** from the RosettaCommons
  channel — no separate installer step, and it covers Apple Silicon, which the
  pip installer does not.
- **Correctness fixes that change results.** The PDB parser read fixed-column
  records instead of splitting on whitespace (it had been silently dropping
  atoms and deriving docking boxes from the survivors); receptor preparation
  now strips heterogens; the triple-mutation CSV sorts on the right column;
  and double/triple scans no longer pair two substitutions at the same
  residue. See CHANGELOG.md before comparing new numbers with old ones.
- **Failures are contained and explained.** One unreadable pose no longer
  aborts a whole docking batch, a pair is marked complete only once its score
  is written, and a failed Vina run reports the tail of its log.


## System Requirements

| Requirement | Minimum |
|-------------|---------|
| Python | 3.11 or 3.12 |
| RAM | 8 GB (16 GB recommended for PyRosetta) |
| Disk | ~6 GB (PyRosetta installation) |
| OS | Linux, macOS (Intel and Apple Silicon); Windows via Docker or WSL2 |

PyRosetta has no native Windows build by any route, so Windows runs MUTADOCK
through Docker or WSL2. The conda environment brings AutoDock Vina with it;
install it [separately](https://autodock-vina.readthedocs.io/en/latest/installation.html)
only if you are not using conda.


## Installation

Every route needs the same heavy native stack — PyRosetta, OpenMM, PDBFixer,
RDKit and AutoDock Vina. conda installs all of it, including PyRosetta, in one
command, so start there. Use Docker when you want a pinned, reproducible image
or you are on Windows, where PyRosetta has no native build at all.

### Option A: conda (recommended)

`environment.yml` pins the full stack: conda-forge for everything including
the AutoDock Vina Python bindings (`vina`), plus PyRosetta from the
RosettaCommons channel. One command, no separate PyRosetta step:

```bash
conda env create -f environment.yml
conda activate mutadock
pip install .            # mutadock itself + its CLI entry points
```

PyRosetta is licensed separately (free for academic use, paid otherwise —
see [the licence page](https://els2.comotion.uw.edu/product/pyrosetta));
creating the environment accepts it on your behalf. If
`conda.rosettacommons.org` is slow where you are, the east-coast mirror is
`conda.graylab.jhu.edu`.

### Option B: Docker

PyRosetta, OpenMM, PDBFixer, RDKit, and AutoDock Vina all have heavy native
dependencies that are easy to get wrong with a plain `pip install`. The
bundled `Dockerfile` builds a complete, working environment (conda-forge
stack + PyRosetta) in one step:

```bash
docker build -t mutadock .
docker run --rm -it mutadock md_quick --pdb-id 4QJR --mutation A:386:ASN:HIS --ligand-code imatinib -c data/config.txt
```

The image deliberately does not include AutoSite (ADFRsuite has no conda/PyPI
package), so `md_quick` inside the container needs an explicit search box.
`data/config.txt` ships with the image and holds the box for the bundled 4QJR
example; supply your own for any other target, or install ADFRsuite into the
image if you want automatic pocket detection.

Mount your own files and collect outputs on the host:

```bash
docker run --rm -it -v "$PWD/work:/work" -w /work mutadock md_mutate -i /work/protein.pdb
```

The GUI runs from the image too, which is the easiest way to get one with
PyRosetta present — without it the ΔΔG tabs show as unavailable:

```bash
docker run --rm -it -p 127.0.0.1:8765:8765 -v "$PWD/work:/work" mutadock \
  md_gui --host 0.0.0.0 --unsafe-host --no-browser \
         --workdir /work --state-dir /work/.mutadock-gui
```

Then open the `http://127.0.0.1:8765/auth?token=…` URL it prints.

The two host flags look alarming but are not: the GUI binds loopback by
default, which inside a container only the container could reach, so it has
to bind `0.0.0.0` to be published at all. Publishing it as
`127.0.0.1:8765:8765` rather than `8765:8765` is what keeps it off the
network — Docker then accepts connections from this machine only, the same
exposure as running `md_gui` natively. Keep both port numbers the same: the
server checks the `Host` header against its own port, so
`-p 127.0.0.1:9000:8765` is refused. `--state-dir` keeps the job history on
the mounted volume so `--rm` does not throw it away.

### Option C: pip

Fine for the CLI and the GUI, but it cannot install the native stack for
you — expect to fetch PyRosetta, OpenMM and PDBFixer yourself.

```bash
pip install mutadock

# PyRosetta, needed for every ΔΔG command
python -m pip install pyrosetta_installer
python -c "import pyrosetta_installer; pyrosetta_installer.install_pyrosetta()"

# receptor preparation
conda install -c conda-forge pdbfixer openmm
```

The PyRosetta installer has no wheel for Apple Silicon or Windows. On a Mac
use conda (Option A), which does have a native `osx-arm64` build; on Windows
use Docker or WSL2.


## Quick Start

The `data/` directory in this repository contains a sample receptor (`4QJR.cif`) and ligand (`Ligand.sdf`) you can use to try the workflow immediately.

### The 30-second demo: `md_quick`

One command takes a **PDB ID**, a **mutation**, and a **ligand code**, and gives you a ΔΔG plus a docked pose — fetching the structure from RCSB and the ligand from PubChem automatically:

```bash
md_quick --pdb-id 4QJR --mutation A:386:ASN:HIS --ligand-code imatinib
```

It fetches + cleans the structure, computes the ΔΔG for that single mutation, builds the mutant, fetches the ligand, finds the pocket with AutoSite (or pass `-c config.txt`), docks, and writes the standard `reports/` bundle. Use `-i protein.pdb` for a local structure, `--ligand-file lig.sdf` for a local ligand, or `--ligand-code 2244` / `cid:5291` / `name:aspirin` for PubChem. Requires the `autosite` binary (ADFRsuite) on PATH when no config is given.

Scores depend on the input structure and protocol, so treat the values printed by
the demo as results rather than fixed expected output. Pass `--seed` to reproduce
a docking run exactly.

The staged tools below give you full control over each step.

### Prefer clicking: `md_gui`

```bash
md_gui                       # serves the current directory
md_gui --workdir ~/my/project
```

It prints a URL with a one-time token; open it and you get a tab per
workflow, a job queue with a live log, and a results browser for the ΔΔG
and docking tables. It runs the same console scripts documented below, so
anything you can do here you can also do from a terminal — and each tab
shows you the exact command first. See
[Graphical interface](#graphical-interface-md_gui) for the detail.

### 1. Generate mutation candidates

```bash
md_csv_generator -i data/4QJR.cif -o mutations.csv -O mutations_all.csv
```

Use a different substitution matrix (downloaded automatically if not present locally):

```bash
md_csv_generator -i data/4QJR.cif --matrix BLOSUM62
```

Use a custom matrix file:

```bash
md_csv_generator -i data/4QJR.cif --matrix-file /path/to/my_matrix.txt
```

### 2. Run the full mutation pipeline

```bash
md_mutate -i data/4QJR.cif
```

This generates all output files described in the [Mutation Output](#mutation-output) table and produces `4QJR_modified_mutants.txt` listing every mutated PDB for use with `md_dock`.

### 3. Dock receptors against a ligand

Create a ligand list:

```bash
echo "data/Ligand.sdf" > ligands.txt
```

Then dock against all mutants (or any receptor list):

```bash
md_dock -r 4QJR_modified_mutants.txt -l ligands.txt -c config.txt
```


## Using MUTADOCK with coding agents

MUTADOCK ships **agent skills**: focused Markdown guides that teach Claude Code,
Codex and other agents following the [Agent Skills](https://agentskills.io/specification)
convention how to drive the library — the CLI flags, the ΔΔG protocols and units,
how to size a run that would otherwise take hours, and the common input failures.

| Skill | Use it for |
|-------|------------|
| `mutadock-setup` | Installing or verifying PyRosetta, Vina, meeko, pdbfixer/openmm, AutoSite |
| `mutadock-quickstart` | A one-command end-to-end run with `md_quick` |
| `mutadock-mutation` | Planning and running ΔΔG scans; writing mutant PDBs |
| `mutadock-docking` | Batch docking, search boxes, reproducible seeds |
| `mutadock-results` | Reading the CSVs and reports; computing ΔΔG_binding |
| `mutadock-debugging` | Chain, residue, ligand and structure input failures |
| `mutadock-python-api` | Scripting MUTADOCK from Python |

**Working in a clone** — just start your agent at the repository root:

```bash
git clone https://github.com/naisarg14/mutadock && cd mutadock
claude        # or: codex
```

Claude Code reads `CLAUDE.md` and `.claude/skills/`; Codex reads `AGENTS.md` and
`.agents/skills/`. Both trees are committed, so skills are discovered
automatically — ask in plain language ("plan a ΔΔG scan around residue A386"),
or invoke one explicitly with `/mutadock-mutation` (Claude Code) or
`$mutadock-mutation` (Codex).

**Working anywhere else** — install the skills once from the pip package:

```bash
md_skills list                             # what's bundled
md_skills install --claude --codex --user  # ~/.claude/skills and ~/.agents/skills
md_skills install --project ~/my-study     # that project only
```

Skills are guidance, not an installer: running a workflow still needs the
MUTADOCK environment described under [Installation](#installation).

Contributors: `.agents/skills/` is the source of truth and `.claude/skills/` is
a generated mirror. After editing a skill, run
`python scripts/sync_agent_skills.py`; `pytest tests/test_skills` fails if the
trees drift or a skill names a command that does not exist.


## How-To Guide

### Mutation Studies

`md_mutate` takes a PDB or CIF file and runs the complete mutation and ΔΔG pipeline.

```bash
md_mutate -i protein.pdb
md_mutate --pdb-id 4QJR              # fetch the structure from RCSB instead of -i
md_mutate -i protein.pdb -o results/ # write all outputs to results/
md_mutate -h                         # all options
```

Provide exactly one of `-i/--input` (a local `.pdb`/`.cif` file) or `--pdb-id` (a
4-character RCSB accession, downloaded automatically). `md_mutate` also warns when
the input contains multiple models or chains, similar chain sequences, alternate
conformations (altlocs), or insertion codes, since these can make chain selection
and residue numbering ambiguous. Inspect these warnings and isolate the intended
chain(s) before interpreting results.

By default every output file is written next to the input structure. Pass
`-o/--output-dir DIR` to collect them in `DIR` instead (created if absent); the
paths recorded in `*_mutants.txt` point into `DIR`, so they remain valid input
for `md_dock`.

`md_mutate` appends to its checkpoint CSVs by default and skips completed items,
so rerunning an interrupted job resumes it. The direct `md_ddg_single`,
`md_ddg_double`, and `md_ddg_triple` commands also support `--resume`. Use
`--no-append` when you intentionally want a fresh run.

#### Mutation Output

| # | File | Description |
|---|------|-------------|
| 1 | `protein_modified_mutations_all.csv` | All possible single-residue substitutions |
| 2 | `protein_modified_mutations.csv` | Substitutions with positive matrix score |
| 3 | `protein_modified_mutations_ddG.csv` | ΔΔG for each mutation in file 2 |
| 4 | `protein_modified_mutations_ddG_sorted.csv` | File 3 sorted lowest→highest ΔΔG |
| 5 | `protein_modified_double_ddg.csv` | Double-mutation ΔΔG combinations |
| 6 | `protein_modified_double_ddg_sorted.csv` | File 5 sorted |
| 7 | `protein_modified_triple_ddg.csv` | Triple-mutation ΔΔG combinations |
| 8 | `protein_modified_triple_ddg_sorted.csv` | File 7 sorted |
| 9 | `protein_modified_mutants.txt` | List of mutated PDB paths (direct input for `md_dock`) |

#### ΔΔG rigor and units (read this before trusting the numbers)

ΔΔG is computed as `score(mutant) − score(wild-type self-mutation reference)`, where **both** sides run the identical repack(+minimization) protocol — so a null WT→WT mutation scores ≈ 0 and the values are not biased toward "stabilizing."

- **Units:** `ddG_value` is in **Rosetta Energy Units (REU), not kcal/mol.** A `ddG_kcal` column is also written, and reports show both. REU ≈ but ≠ kcal/mol.
- **Scaling factor:** the default REU→kcal/mol factor is `0.34` (≈ 1/2.94; the ref2015 `cartesian_ddg` convention, Park et al. 2016). Override it per run with `--reu-to-kcal FACTOR`; modifying installed package code is not required.
- **Protocol (`--protocol`, default `min`):** the recorded protocol is written to a `ddG_protocol` column, and reports flag screening-only runs.

  ```bash
  md_mutate -i protein.pdb                       # default: 'min' = repack + backbone/side-chain minimization (reliable)
  md_mutate -i protein.pdb --protocol cartesian  # ref2015_cart + Cartesian minimization (most accurate, cartesian_ddg style; slowest)
  md_mutate -i protein.pdb --protocol fast        # single repack, NO minimization — SCREENING ONLY (see warning below)
  md_mutate -i protein.pdb --replicates 3         # mean ± SD over 3 stochastic repacks (adds ddG_sd, n_replicates)
  md_mutate -i protein.pdb --pack-radius 10 --reu-to-kcal 0.29
  ```

  > **Why `min` is the default, not `fast`:** a single repack with **no minimization** can leave clashes it can't relieve — and because ΔΔG uses a wild-type self-reference, a failed WT repack can make a *destabilizing* mutation rank as the top *stabilizer* (observed: a site flipping from +69 REU to −375 REU). Minimization relieves those clashes and fixes it. `--protocol fast` (~1 min/proteome vs ~12 min for `min`, ~30 min for `cartesian`) is retained for **screening only** and its reports carry a "SCREENING ONLY — values unreliable" banner.
  >
  > For research-grade numbers prefer `--protocol cartesian` and `--replicates 3`+. The cartesian_ddg protocol is cited in Park, H. *et al.* (2016) *J. Chem. Theory Comput.* **12**(12):6201–6212, doi:10.1021/acs.jctc.6b00819.

### Generating Mutant PDB Files

Use `md_generate_pdb` to apply one or more specific mutations to a PDB and write the mutant structure(s) directly — no ΔΔG scoring required.

**Single mutation on the command line:**

```bash
md_generate_pdb -i protein.pdb -m A:386:ASN:ALA
# omit the wild-type AA if unknown:
md_generate_pdb -i protein.pdb -m A:386:ALA
```

**From a CSV file (one independent PDB per row):**

```bash
md_generate_pdb -i protein.pdb -c mutations.csv
```

CSV format:

```
chain,position,wtAA,prAA
A,386,ASN,ALA
B,45,GLY,VAL
```

`wtAA` is optional (used for output file naming). Column names are case-insensitive and common aliases (`old_aa`, `new_aa`, `from`, `to`) are accepted.

**Compound mutant** (all CSV mutations applied to a single pose):

```bash
md_generate_pdb -i protein.pdb -c mutations.csv --compound
```

**Custom output folder:**

```bash
md_generate_pdb -i protein.pdb -c mutations.csv -o ./mutants/
```

Output files are named `{stem}_{WTAA}-{CHAIN}{POS}-{NEWAA}.pdb` (e.g. `protein_ASN-A386-A.pdb`).

### Docking Studies

```bash
md_dock -r receptors.txt -l ligands.txt -c config.txt
md_dock -r receptors.txt -l ligands.txt -c config.txt -o results/  # collect outputs in results/
md_dock -r receptors.txt -l ligands.txt -c config.txt --seed 19    # reproducible run
md_dock -h   # all options
```

Every receptor in `receptors.txt` is docked against every ligand in `ligands.txt`. Receptors can be `.pdb` or `.cif` — they are fixed and converted to PDBQT automatically.

By default docking outputs go to an `out/` folder next to each receptor. Pass
`-o/--output-dir DIR` to collect poses, logs, `docking_results.csv`, and the
`*_completed.txt` resume file in a single `DIR` instead. Prepared PDBQT files and
AutoSite caches still live next to their inputs so they can be reused across runs.
Completed receptor–ligand pairs are skipped automatically; use
`--ignore-existing` to dock them again. The default seed is `19`. It can also be
set as `seed = ...` in the configuration file, while an explicit CLI `--seed`
takes precedence. The CSV records the search box, exhaustiveness, and seed for
every result.

#### Docking Output

| # | Output | Description |
|---|--------|-------------|
| 1 | PDBQT files | Prepared receptor and ligand files |
| 2 | `*_log.txt` | Vina output with binding scores per combination |
| 3 | `*_out.pdbqt` | Raw multi-pose Vina output |
| 4 | `*_out.sdf` | Extracted best pose for visualization |
| 5 | `docking_results.csv` | Affinities plus search-box, exhaustiveness, and seed provenance |
| 6 | `*_completed.txt` | Resume checkpoint containing completed receptor–ligand pairs |

### Reports

Every `md_mutate` and `md_dock` run automatically produces a **self-contained
report** so you don't have to open the raw CSVs by hand:

- `report.html` — a single file (opens offline / emails cleanly) with a ΔΔG
  distribution, a top-stabilizing-mutations table + chart, a docking-affinity
  chart + table, and an **interactive 3D viewer of the top mutant pose** (NGL,
  inlined).
- `report.pptx` — the same content as presentation slides.
- `figures/` — each chart also saved as a standalone PNG, ready to drop into
  your own slides or manuscript.

Everything is collected in a **`reports/` folder** inside the run's output
directory:

```
results/reports/
├── figures/
│   ├── ddg_distribution.png
│   ├── top_mutations.png
│   ├── docking_affinity.png
│   └── top_mutant_structure.png
├── report.html
└── report.pptx
```

Add `--no-report` to skip report generation. Rebuild (or build from an older
run) at any time with `md_report`:

```bash
md_report -d results/                 # writes results/reports/{report.html,report.pptx,figures/}
md_report -d results/ --html-only     # HTML only
md_report -d results/ -o custom_dir/ --top 20   # write reports into custom_dir/ instead
md_report -h
```

Using the **same** `-o/--output-dir` for `md_mutate` and then `md_dock` yields a
single combined report showing both ΔΔG and docking affinities.

Reporting needs `matplotlib`, `python-pptx`, and `jinja2` (installed
automatically with `mutadock`).


## Graphical interface: `md_gui`

Prefer clicking to typing? `md_gui` starts a small local web server and opens a
page that fills in the same commands for you:

```bash
md_gui                                   # serves the current directory
md_gui --workdir ~/projects/kinase       # or any other folder
md_gui --workdir . --allow-dir /data/pdb # let it read inputs from elsewhere too
```

It prints a URL containing a one-time token:

```
    http://127.0.0.1:8765/auth?token=...
```

Open that URL (it also works from a Windows browser when the server runs under
WSL). The page has a tab per workflow:

- **Quick run / Mutation scan / Docking / Step tools / Report** — forms built
  from each command's own `--help`, so the GUI can never drift from the CLI.
  Every tab shows the exact command before it runs, with a Copy button, and
  warns you when a run is expensive (a default `md_mutate` takes hours).
- **Jobs** — live log, queue (one compute job at a time by default), and a
  Cancel button that stops the whole process tree, Vina subprocesses included.
- **Results** — ΔΔG and docking tables with sorting and paging, the
  self-contained HTML report, figures, poses, and docking logs. ΔΔG stays
  labelled in REU with its protocol and replicate count; docking shows the seed
  and search box.

Nothing is sent anywhere: the server binds to `127.0.0.1`, needs the printed
token, and only reads or writes inside `--workdir` and any `--allow-dir` paths.
It is a convenience layer for your own machine, not a multi-user service — do
not expose it to a network. `md_gui` adds no dependencies beyond the standard
library.

| Flag | Meaning |
|------|---------|
| `-w, --workdir DIR` | Default working directory and file-browser root (default: `.`) |
| `--allow-dir DIR` | Extra readable/writable directory; repeatable |
| `--port N` | Port (default: 8765; falls back to a free one) |
| `--max-jobs N` | Concurrent compute jobs (default: 1) |
| `--state-dir DIR` | Job history and logs (default: `~/.mutadock/gui`) |
| `--no-browser` | Do not open a browser tab |


## CLI Reference

| Command | Description |
|---------|-------------|
| `md_quick` | One-shot demo: PDB ID + mutation + ligand code → ΔΔG + docked pose + report |
| `md_mutate` | Full mutation + ΔΔG pipeline from a PDB/CIF file |
| `md_dock` | Batch receptor–ligand docking |
| `md_vina_dock` | Direct AutoDock Vina CLI wrapper |
| `md_csv_generator` | Generate all possible substitutions with matrix scoring |
| `md_csv_sort` | Sort any CSV by column name or number |
| `md_ddg_single` | Calculate single-mutation ΔΔG from a mutations CSV |
| `md_ddg_double` | Calculate double-mutation ΔΔG combinations |
| `md_ddg_triple` | Calculate triple-mutation ΔΔG combinations |
| `md_generate_pdb` | Generate mutant PDB file(s) from a single mutation or a CSV list |
| `md_report` | Build a self-contained HTML + PPTX report from a run directory |
| `md_skills` | Install the bundled agent skills for Claude Code / Codex |
| `md_gui` | Offline browser GUI for every command above, plus a results viewer |


## Python API

```python
# --- Mutation ---
from mutadock.mutation.csv_generator import generate_csv
from mutadock.mutation.helpers import resolve_matrix, load_matrix

# Generate mutation CSV with default matrix (PAM250)
generate_csv("data/4QJR.cif")

# Use BLOSUM62 (downloaded automatically if absent)
generate_csv("data/4QJR.cif", matrix="BLOSUM62")

# Resolve a bundled or downloadable matrix by name
score_dict = resolve_matrix("PAM250")     # works in source and installed packages
score_dict = resolve_matrix("PAM30")      # downloads PAM30 from NCBI if needed

# Or load a custom matrix file directly
score_dict = load_matrix("/path/to/custom_matrix")

# --- Generate mutant PDB ---
from mutadock.mutation.generate_mutant_pdb import generate_pdb

# Single mutation
outputs = generate_pdb("protein.pdb", [{"chain": "A", "position": 386, "wtAA": "ASN", "prAA": "ALA"}])

# Multiple independent mutants from a list
mutations = [
    {"chain": "A", "position": 386, "wtAA": "ASN", "prAA": "ALA"},
    {"chain": "B", "position": 45,  "wtAA": "GLY", "prAA": "VAL"},
]
outputs = generate_pdb("protein.pdb", mutations, output_folder="./mutants/")

# One compound mutant (all mutations on the same pose)
outputs = generate_pdb("protein.pdb", mutations, output_folder="./mutants/", compound=True)

# --- Docking ---
from mutadock.docking.vina_helper import prepare_receptor, prepare_ligand, dock_vina

prepare_receptor("data/4QJR.cif", "receptor.pdbqt")        # PDB or CIF
prepare_ligand("data/Ligand.sdf", "ligand.pdbqt")

dock_vina(
    receptor="receptor.pdbqt",
    ligand="ligand.pdbqt",
    output="output.pdbqt",
    log_file="vina.log",
    center=[10.0, 5.0, 20.0],
    box_size=[20.0, 20.0, 20.0],
    seed=19,
)
```


## Troubleshooting

**`mk_receptor: command not found`**
meeko is not installed or not on PATH.
```bash
pip install meeko
```

**`pdbfixer` / `openmm` import error during receptor preparation**
```bash
conda install -c conda-forge pdbfixer openmm
# or
pip install pdbfixer openmm
```

**PyRosetta fails to install**
Prefer the conda channel — it covers more platforms than the pip installer,
which has no wheel for Apple Silicon:
```bash
conda install -c conda-forge -c https://conda.rosettacommons.org pyrosetta
```
Failing that, the pip installer handles licence and platform detection:
```bash
python -m pip install pyrosetta_installer
python -c "import pyrosetta_installer; pyrosetta_installer.install_pyrosetta()"
```
Neither route has a Windows build. Use Docker or WSL2 there. On Linux ARM
the newest conda build is from 2023 and the pip installer has none at all,
so build the image for `linux/amd64` (the Dockerfile pins this).

**`vina: command not found`**
Vina is not bundled with mutadock. Install it from the [official guide](https://autodock-vina.readthedocs.io/en/latest/installation.html).

**Matrix download fails**
If NCBI FTP is unreachable, download the matrix manually and use `--matrix-file`:
```bash
md_csv_generator -i protein.pdb --matrix-file /path/to/PAM30
```

PAM250 and BLOSUM62 are included with MUTADOCK. Other downloaded matrices are
cached in `~/.cache/mutadock/matrices`; set `MUTADOCK_DATA_DIR` to use a different
cache directory.

**An external preparation or docking command times out**

The default limits are 900 seconds for receptor preparation, 1800 seconds for
AutoSite, and 3600 seconds for Vina. Override them with
`MUTADOCK_RECEPTOR_PREP_TIMEOUT`, `MUTADOCK_AUTOSITE_TIMEOUT`, and
`MUTADOCK_VINA_TIMEOUT`, respectively. Set a value to `0` to disable that timeout.

**CIF file not recognized**
PDBFixer and BioPython both support `.cif` natively. Make sure the file extension is `.cif` or `.pdb` — other extensions are not accepted.


## Benchmarks and reproducibility

The code, input guidance, and compact result tables used for the MUTADOCK
benchmark analyses are available in the
[MUTADOCK benchmarks repository](https://github.com/naisarg14/mutadock-benchmarks).
It includes the BCR-ABL/imatinib validation and the PLATINUM benchmark workflow.


## Applications

- **Protein Engineering:** Identify stabilising mutations for therapeutic proteins
- **Drug Discovery:** Screen mutant variants for changes in binding affinity
- **Biochemical Research:** Study how point mutations alter protein–ligand interactions


## Contributing

Bug reports and pull requests are welcome at [github.com/naisarg14/mutadock](https://github.com/naisarg14/mutadock/issues). Please open an issue before submitting a large PR so we can discuss the approach.


## Documentation

Full API reference: [mutadock.readthedocs.io](https://mutadock.readthedocs.io/en/latest/)


## License

[GNU General Public License v3.0](LICENSE) — © 2026 Naisarg Patel


## Contact

[naisarg.patel14@hotmail.com](mailto:naisarg.patel14@hotmail.com)
