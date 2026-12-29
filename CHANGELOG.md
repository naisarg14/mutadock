# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [2.4.0] - 2026-12-29

### Added
- **`md_gui`** — an offline, local-only web GUI for the whole CLI surface. It
  starts a stdlib `ThreadingHTTPServer` on `127.0.0.1`, serves one
  self-contained page (no CDN, no network access), and runs the real console
  script entry points as subprocesses. Tabs for Quick run, Mutation scan,
  Docking, Step tools and Report; a Jobs tab with a live log, a one-at-a-time
  compute queue and a Cancel button that terminates the whole process tree
  (Vina children included); and a Results tab with sortable, paged ΔΔG and
  docking tables, the HTML report in a sandboxed frame, figures, poses and
  logs. Adds no dependencies.
- Every CLI module now exposes `build_parser()`, so the GUI derives its forms —
  flags, types, defaults, choices, mutually exclusive groups — from the real
  argparse parser instead of a duplicate description that could drift. The
  parsers themselves are unchanged.
- `tests/test_gui/` — covering entry-point resolution, argv building and
  validation, the path allow-list (including symlink escapes), the job
  lifecycle and process-tree cancellation, the HTTP auth/CSP model, the results
  summaries, and packaging.
- **`--seed` for ΔΔG runs, and a `rosetta_seed` provenance column.** Rosetta's packer is stochastic, so two identical `md_mutate`/`md_ddg_*` invocations returned different numbers, nothing recorded which run produced which, and `--replicates` was the only acknowledgement that the values move at all — while the docking side had had a fixed default seed and full provenance in `docking_results.csv` for several releases. The new flag (default 19, matching the Vina default) pins the RNG with `-constant_seed -jran`, the value is written to every ΔΔG CSV, and `--resume` now refuses to mix seeds as it already refused to mix protocols. `--seed 0` leaves Rosetta to seed itself.

### Changed
- **PyRosetta now installs with the rest of the conda environment**, from the RosettaCommons channel, instead of needing a separate `pyrosetta_installer` run afterwards. `conda env create -f environment.yml` is now the whole story. The channel also reaches platforms the pip installer does not: on Apple Silicon that installer has no wheel and aborts outright, while the channel has native `osx-arm64` builds. It is left unpinned on purpose, because the newest release is not built for every platform and Python version at once — on `osx-arm64` there is no py311 build of the very latest, so the solver takes the newest that fits. Neither route has a Windows build; use Docker or WSL2 there. The pip install path keeps `pyrosetta-installer` as a dependency, since no conda channel applies to it.
- **The Dockerfile pins `linux/amd64` and drops its separate PyRosetta step.** The step is redundant now the environment carries it, and would have layered a pip copy over the conda one. The platform pin matters on Apple Silicon: PyRosetta's newest `linux-aarch64` conda build is from 2023 and the pip installer has no ARM Linux wheel at all, so a native ARM build cannot get a current PyRosetta — it now runs under Rosetta 2 instead of failing late.
- **The Docker image documents how to run the GUI, and exposes its port.** The image is the one place PyRosetta is reliably present, so it is where `md_gui` is most useful — but the GUI binds loopback, which inside a container only the container can reach, and nothing said so. The Dockerfile and README now carry the full recipe, including why `--host 0.0.0.0` is safe when the port is published as `127.0.0.1:8765:8765`, why both port numbers must match the `Host` check, and how to keep job history across `--rm`. No new packages: the GUI is stdlib-only and the report tooling it shells out to was already in `environment.yml`.
- **The GUI has been restyled.** It was the generic card layout -- identical panels at one radius, the same soft shadow under each, a stock blue accent -- none of which said anything about protein work. It is now a monochrome graphite instrument panel with a single petrol accent, hairlines instead of shadows, and amber reserved for exactly two meanings: what a run will cost, and the destabilizing end of a ddG. Anything you could type into a terminal (paths, flags, commands, numeric cells) is set in mono; prose is not.
- **The command is pinned to the bottom of the run view** and assembles as you fill the form, instead of sitting in a panel you had to scroll to. The GUI's promise is that it runs the command you could have typed, so that string is kept in sight. Its left edge carries the run's cost: teal for seconds, amber for minutes, red for a job that can take hours.
- A path field and its Browse button no longer wrap onto separate lines in a narrow column.
- The eight separate `init("-mute all")` calls across the mutation package are now one `helpers.init_rosetta()`, so the Rosetta flags cannot drift between entry points. Each of those sites also swapped `sys.stdout` by hand to silence `init()`, leaking a file descriptor and leaving stdout pointed at `/dev/null` if anything raised in between; the shared helper uses `contextlib.redirect_stdout`.

### Fixed
- **`read_pdb_file` silently dropped atoms, and the docking box was derived from the survivors (results change).** The parser matched PDB records with a whitespace-delimited regular expression, but PDB is a fixed-column format. Adjacent numeric fields merge whenever they are wide (`1.00101.86` for a B-factor >= 100, `-9.394-103.472` for large negative coordinates), atom names contain digits (`CG2`, `O5'`), elements can be two characters (`CL`, `ZN`, `FE`), and RCSB pads records past column 80 — each of which caused a record to be skipped with no warning. The repository's own `data/4QJR.pdb` parsed to **0 of 2294 atoms**, and PyRosetta-generated mutant PDBs to 0 of ~3950, raising a confusing "no atoms found" error; partially parsing files were worse, yielding a plausible but wrong box (one benchmark receptor parsed 278 of 445 atoms, displacing the box centre by 3.05 Å and shrinking it from 32.1 Å to 24.6 Å). Records are now read by column offset, and any record with unreadable coordinate columns is counted and reported as a warning instead of passing silently. **Auto-detected boxes (`md_dock`/`md_quick` without `-c`) move, so affinities from earlier runs are not comparable with new ones.**
- `data/*.pdb` is no longer swept up by the blanket `*.pdb` ignore rule, so the bundled example structure ships with the repository again.
- **The published API reference was missing entirely (404 on readthedocs.io).** `.readthedocs.yaml` had no `python:` section, so Read the Docs installed Sphinx but not the project, and every `automodule` directive failed on `import pandas`/`Bio`/`openmm` — leaving the site serving an old successful build from several releases back. The project is now installed with its `docs` extra, and `autodoc_mock_imports` covers `pyrosetta` (installed by `pyrosetta_installer`, never available to a docs builder, and imported at module level by `predict_ddG`) and `vina` (Linux-x86_64 wheels only). A local build now produces the full reference.
- `docs/conf.py` reads the version from the installed package metadata instead of restating it; the hard-coded value had drifted to 2.2.2. It also no longer declares a `templates_path` directory that does not exist, which warned on every build.

- **A failed Vina run now says what went wrong.** `dock_vina` raised `DockingRunError("Check the error in <log>")` and `md_dock` logged that and continued, so a systematically broken setup — a box with no receptor in it, a receptor that parsed to zero atoms, out of memory — produced N identical unhelpful lines, a successful-looking exit and an empty report. The exception now carries the exit code and the last 20 lines of the Vina log.

- **`md_quick` crashed on the second run in the same output directory.** `run_autosite` creates its output directory with `exist_ok=False`, which `md_dock` handles by removing a stale one first; `md_quick` did not, and its default output directory is deterministic (`mdquick_<ID>`). Re-running the README's flagship demo command therefore ended in an unhandled `FileExistsError` — after the expensive ΔΔG step had already been repeated. `run_autosite` now takes `reuse=`, which removes and rebuilds the directory rather than reusing stale maps, and `md_quick` passes it.

- **One unreadable pose file aborted the whole docking batch.** `vina_split` raises `DockingError` when a pose file carries no `VINA RESULT` line and `RuntimeError` when meeko cannot convert it, but it was called inside a `try` whose only handler was `except EOFError`. Every other failure in the per-pair loop was caught and skipped; this one escaped as an unhandled traceback, so an overnight 500-pair screen could die on pair 7 and lose the remaining 493. Pose-extraction failures are now logged and skipped like the rest.
- **A pair was marked complete even when its affinity never reached the CSV.** A failure in `add_score_to_csv` was caught and logged, and then the pair was appended to `*_completed.txt` unconditionally — so the next resumed run skipped it, the number was lost for good, and the CSV was quietly short a row. The marker is now written only after the score has been recorded.

- **Double and triple scans paired substitutions at the same residue (results change).** `combinations()` was applied to the single-mutation CSV with no check that the rows named different sites. Since that CSV holds up to 19 substitutions per residue and `md_mutate` feeds the top 100 rows into the double scan, a hot position reliably contributed several. `apply_mutations` applies substitutions one at a time, so the second simply overwrote the first: the structure scored was a *single* mutant, written out as a double with two different `prAA` values, and `generate_double_mutation` then built a PDB for a mutant that cannot exist. The wild-type reference was wrong in the same way, `wt_reference_score(pose, [p, p])` self-mutating one site twice. Combinations that name a residue more than once are now skipped before any pose work, and the number skipped is logged. Chain is part of the identity, so chain A 386 with chain B 386 is still a genuine double.

- **The triple-mutant ΔΔG CSV was sorted by the wrong column (selection changes).** `np_mutation` passed `col_num=11` when sorting the triple results, an index copy-pasted from the double CSV where 11 genuinely is `double_ddG_value`. In the triple header, column 11 is `mut3_wtAA`, so a multi-hour triple scan was ordered **alphabetically by the third site's wild-type residue**. The ΔΔG values themselves were correct, but the ranking was arbitrary — and `-T/--triple` writes mutant PDBs for the first N rows of that ranking, so the structures carried into docking were effectively chosen at random. All three sort calls now pass `col_name=` and fail loudly on a typo.

- **Receptor preparation kept heterogens, co-crystallised ligands included (results change).** `prepare_receptor` ran PDBFixer without `removeHeterogens`, so crystallographic waters, buffer components (glycerol, PEG, sulfate) and any bound ligand were carried into the receptor PDBQT — docking into a pocket still occupied by the molecule being docked into it. Heterogens are now removed by default and the removed residues are logged by name and count; pass `--keep-heterogens` to `md_dock`/`md_quick` to restore the previous behaviour. Note this strips modified residues such as MSE (selenomethionine) too; substituting them for their standard equivalents is not yet implemented.
- **Receptor protonation pH is now settable** with `--ph` on `md_dock`/`md_quick` (default 7.0, unchanged). It was previously hard-coded, which left an outcome-relevant choice invisible — histidine protonation in particular changes the hydrogen-bond geometry Vina scores.

- **`read_config` substituted a box at the origin for a missing or mistyped key (results change).** Every key fell back to a default, including the search box centre, so a single typo — `center_X` with a capital X — moved the box about 22 Å, docking proceeded, and `docking_results.csv` recorded `center_x = 0.0`: provenance that was accurate about the wrong run. `center_x`, `center_y` and `center_z` are now required and a missing one raises `ConfigError`. Keys are matched case-insensitively, unrecognised keys are reported as warnings instead of being dropped in silence, non-numeric values raise instead of falling back, and `num_modes` is accepted as an alias for `n_poses` so a genuine AutoDock Vina config can be reused. **A config that relied on the old centre default will now fail rather than dock into the origin.**
### Security
- `md_gui` is a convenience layer for a single local user, not a multi-user
  service. It binds to loopback only, exchanges a one-time URL token for an
  `HttpOnly; SameSite=Strict` session cookie, requires a custom header on every
  API call (so no cross-origin preflight can succeed), checks `Host` and
  `Origin`, sends no CORS headers, and serves the page under a nonce CSP.
  Every path is canonicalised and checked against `--workdir` / `--allow-dir`.
  Generated reports are served into an opaque sandboxed origin so their inline
  scripts cannot reach the API, and all other files are served as text, image
  or download under `sandbox; default-src 'none'`.


## [2.3.0] - 2026-11-06

### Added
- **Agent skills.** Seven task-focused guides (`mutadock-setup`, `-quickstart`, `-mutation`, `-docking`, `-results`, `-debugging`, `-python-api`) teach Claude Code, Codex and other Agent Skills-compatible agents how to drive MUTADOCK: CLI flags, the fast/min/cartesian trade-off, REU vs kcal/mol, the cost model of a full scan, and the common input failures.
- `AGENTS.md` and `CLAUDE.md` at the repository root, so an agent started in a clone picks up project conventions automatically.
- **`md_skills`** command — `md_skills list|path|install` copies the bundled skills into `~/.claude/skills` and/or `~/.agents/skills` (or a single project) for users who installed from PyPI and never cloned the repository. The skills ship inside the wheel.
- `scripts/sync_agent_skills.py` regenerates the `.claude/skills` mirror from the canonical `.agents/skills` tree, with `--check` for CI.
- `tests/test_skills/` verifies skill frontmatter, `INDEX.md` routing, mirror consistency, and that no skill references an `md_*` command that is not declared in `[project.scripts]`.
- `data/config.txt` — the AutoDock Vina search box for the bundled 4QJR example, used by the Docker quick-start.

### Fixed
- `generate_csv()` now accepts `.cif` as well as `.pdb`, matching the `md_csv_generator` CLI. Previously a CIF reached BioPython's PDB-only parser and failed with an opaque `ValueError: invalid literal for int() with base 10`. Conversion happens before the default output names are derived, so a CIF input no longer yields `NAME.cif_mutations_all.csv`.
- The Docker quick-start in `README.md` and the `Dockerfile` header advertised `md_quick` without `-c`, which cannot work: the image deliberately omits AutoSite, so pocket detection has no binary to call. Both now pass `-c data/config.txt` and state the limitation.


## [2.2.2] - 2026-09-19

### Added
- Local SDF and MOL2 ligand inputs are now validated for a parseable molecule and usable 3-D coordinates before Meeko preparation.

### Changed
- RDKit is now an explicit Python dependency rather than an implicit requirement of ligand preparation.
- Installation, AutoSite, matrix-loading, and generated-output guidance is consistent across the README, Sphinx documentation, environment file, installer scripts, and ignore rules.

## [2.2.1] - 2026-09-18

### Changed
- Updated the PyPI and GitHub README for the 2.2 release series, including current docking outputs, reproducibility controls, resume behavior, input warnings, matrix caching, and subprocess timeout settings.
- Removed the stale fixed-score example and hard-coded coverage badge from the README.

## [2.2.0] - 2026-09-18

### Added
- **Per-item checkpoint/resume for ΔΔG.** `calc_ddg` / `calc_double_ddg` / `calc_triple_ddg` (and `md_ddg_single` / `md_ddg_double` / `md_ddg_triple` via a new `--resume` flag) can now continue an interrupted run: the output CSV is its own checkpoint, so an interruption partway through keeps the rows already computed and only the missing mutations/combinations are recomputed — instead of discarding everything and starting over. Each completed row is flushed immediately, a torn trailing line from a mid-write kill is dropped and recomputed cleanly, and resume refuses to mix rows written under a different `ddG_protocol` or `n_replicates` (it starts fresh in that case). `md_mutate` uses this automatically (driven by the existing append default), upgrading its previous coarse "skip only if the whole file is complete" check to true per-item resume — the same granularity the docking side already had via `*_completed.txt`.
- **Subprocess timeouts for external tools.** `mk_prepare_receptor`, AutoSite, and Vina are now each run with a wall-clock timeout so a single hung job can no longer stall an entire batch — a timeout raises the tool's domain error and the batch loop skips that receptor-ligand combination. Defaults are 15 min (receptor prep), 30 min (AutoSite), and 60 min (Vina), each overridable via `MUTADOCK_RECEPTOR_PREP_TIMEOUT` / `MUTADOCK_AUTOSITE_TIMEOUT` / `MUTADOCK_VINA_TIMEOUT` (seconds; set to `0` to disable that timeout).
- `read_partial_ddg()` helper in `mutation/helpers.py` — reads the complete rows of a partial ΔΔG CSV for resume, dropping any torn trailing line and enforcing a settings match.
- Regression tests: ΔΔG resume identity for single/double/triple (resumed run reproduces the exact row set, `sr` numbering, and `combination` names of a from-scratch run), `read_partial_ddg` guards, and TimeoutExpired→domain-error routing for all three subprocesses (including a real sleeping-subprocess timeout).

### Changed
- Docking result rows now record the Vina seed, box centre, box size, and exhaustiveness so every reported affinity retains its run provenance.
- Vina seed handling is explicit across the CLI and batch workflow; a command-line seed takes precedence over configuration only with a visible warning.
- Ambiguous simultaneous AutoSite and explicit-config requests are rejected instead of silently selecting one search box.
- Structure checks now warn about duplicated or highly similar chains that can unintentionally multiply mutation enumeration and docking work.

### Fixed
- Ligand preparation now adds hydrogens with 3-D coordinates before Meeko conversion, preventing polar hydrogens from being written at the origin and preserving hydrogen-bond donor typing.
- Per-receptor AutoSite boxes are carried through to the corresponding result row instead of being reported as if one global box had been used.
- Docking CSV append logic remains compatible with older result files while avoiding ragged rows when new provenance columns are present.
- AutoSite and Vina subprocess failures now preserve clearer context, and configuration/seed validation rejects invalid or contradictory inputs earlier.
- Substitution matrices now ship inside the installed package, and additional NCBI matrices are cached in a user-writable directory (`~/.cache/mutadock/matrices`, overridable with `MUTADOCK_DATA_DIR`) instead of attempting to write into `site-packages`.

## [2.1.0] - 2026-07-03

### Added
- **Research-grade ΔΔG protocols.** `md_mutate` / `md_quick` / `md_ddg_*` now accept `--protocol {fast,min,cartesian}` (**default `min`**), `--replicates N` (independent estimates → **mean ± SD**, since Rosetta packing is stochastic), `--pack-radius Å`, and `--reu-to-kcal F`. `min` = repack + backbone/side-chain minimization (reliable, ~12 min/proteome); `cartesian` = `ref2015_cart` + Cartesian minimization (most accurate, `cartesian_ddg` style — Park et al. 2016, *J. Chem. Theory Comput.* 12(12):6201, doi:10.1021/acs.jctc.6b00819; ~30 min); `fast` = single repack, no minimization (~1 min, **screening only** — see the Changed note on the default protocol). The chosen protocol is recorded in a `ddG_protocol` column and surfaced in the report (fast-protocol reports carry a "SCREENING ONLY" banner).
- **ΔΔG reported in both REU and kcal/mol.** ΔΔG CSVs gain `ddG_sd`, `ddG_kcal`, `n_replicates`, and `ddG_protocol` columns (and the `double_`/`triple_` equivalents); `ddG_value` remains Rosetta Energy Units (REU). The REU→kcal/mol factor lives in **`src/mutadock/mutation/predict_ddG.py` as `REU_TO_KCAL_SCALE` (default 0.34 ≈ 1/2.94)** and is overridable per run with `--reu-to-kcal`. Reports now show REU + kcal/mol + ± SD and state the units, protocol, and scaling factor explicitly.
- **`md_quick` — the one-command demo.** `md_quick --pdb-id 4QJR --mutation A:386:ASN:HIS --ligand-code imatinib` fetches the structure from RCSB, computes the ΔΔG for that single mutation, builds the mutant, fetches the ligand from PubChem, docks it against the mutant (AutoSite auto-box, or `-c` config), and writes the standard `reports/` bundle — end-to-end in well under a minute. Accepts `-i` local PDB/CIF and `--ligand-file` as alternatives; docking failures still yield the ΔΔG + report.
- **`fetch_ligand(code)`** in `docking/vina_helper.py` — downloads a 3D ligand SDF from PubChem by CID or name (auto-detected; explicit `cid:` / `name:` prefixes accepted), URL-encoding names and validating that the download is a usable SDF (guards against PubChem error pages).
- **Auto-generated run reports** — every `md_mutate` and `md_dock` run now writes a self-contained `report.html` and a `report.pptx` deck (opt out with `--no-report`). The HTML bundles a ΔΔG distribution, a top-stabilizing-mutations table + chart, a docking-affinity chart + table, and an **interactive 3D view of the top mutant pose** (NGL, inlined so the single file opens offline / when emailed). The PPTX mirrors it as presentation slides. Everything is collected in a **`reports/` folder** inside the run's output directory, with each chart also saved as a standalone PNG under `reports/figures/`.
- New `md_report -d <run-dir>` command to (re)build reports from an existing output directory (`--html-only` / `--pptx-only` / `--top N` / `-o/--output-dir`). Using the same `-o` directory for `md_mutate` then `md_dock` yields one combined report.
- New `mutadock.report` subpackage with a reusable `generate_report(output_dir, ...)` API and a documented `RunData` data contract (`discover_run`) that auto-discovers and re-sorts a run's CSVs (robust to the pre-existing triple-sort column quirk) and resolves the top mutant PDB.
- New runtime dependencies for reporting: `matplotlib`, `python-pptx`, `jinja2`. Vendored `ngl.min.js` (NGL 2.3.1) ships in the wheel for the offline 3D viewer.
- `md_mutate -o/--output-dir DIR` writes every output (converted PDB, cleaned PDB, mutation/ddG CSVs, `*_mutants.txt`, and the `mutation_*` folder of mutant PDBs) to `DIR` instead of alongside the input file; the directory is created if absent. Paths recorded in `*_mutants.txt` point into `DIR`, so they remain valid input for `md_dock`
- `md_dock -o/--output-dir DIR` writes docking outputs (poses, logs, `docking_results.csv`, split SDFs, and the `*_completed.txt` resume file) to `DIR` instead of a per-receptor `out/` folder. Prepared PDBQT and AutoSite caches still live next to their inputs so they can be reused across runs
- `md_mutate --pdb-id <ID>` fetches a structure directly from RCSB (e.g. `--pdb-id 4QJR`) instead of requiring a local file with `-i`; the two are mutually exclusive and one is required
- `fetch_pdb()` helper in `mutation/helpers.py` (downloads `https://files.rcsb.org/download/<ID>.pdb`, validates the 4-character code, reuses an already-downloaded file)
- Actionable "residue not found" errors: `md_mutate` now reports the available chains (when the chain is absent) or the chain's residue-numbering span (when only the position is absent) instead of a bare `Residue A386 not found`
- `md_mutate` now warns when the input structure has multiple models (e.g. an NMR ensemble), alternate location indicators, or residue insertion codes — features that silently affect residue numbering
- Test suite with 131 tests across mutation and docking modules (45.45% coverage)
- Regression tests for every correctness fix below (32 new tests): `sort_csv` direction/column handling, first-residue enumeration, non-standard-residue skipping, `clean_pdb` multi-model handling, triple-ddG append predicate, `read_pdb_file` ATOM/HETATM parsing, zero-atom guards, `read_config` values containing `=`, docking-CSV header, `overwrite` flag round-trip, and `.cif`/auto-box docking naming
- `load_matrix()`, `download_matrix()`, `resolve_matrix()` helpers in `mutation/helpers.py` for reading any NCBI-format substitution matrix file
- `--matrix NAME` CLI flag for `md_csv_generator` — auto-downloads from NCBI BLAST FTP if not present locally
- `--matrix-file FILE` CLI flag for `md_csv_generator` — load a custom substitution matrix
- `pyrightconfig.json` for Pylance/pyright import resolution in IDEs
- Coverage badge (45.45%) in README

### Changed
- **Corrected ΔΔG reference (results change).** ΔΔG is now `score(mutant) − score(wild-type *self-mutation* reference)`, where the wild-type side runs the identical repack (+minimization) protocol as the mutant. Previously the wild type was scored raw (unrepacked) while the mutant was repacked, so repacking alone lowered the mutant's energy and biased **every** ΔΔG toward "stabilizing" — a null WT→WT mutation scored ≈ −27 REU instead of ~0. **All ΔΔG values change with this release** (they are lower-magnitude and no longer systematically negative; prior "stabilizing" counts were inflated). Verified: a null self-mutation now yields ≈ 0.00 REU.
- **Default ΔΔG protocol is now `min` (repack + minimization), not a bare repack.** With the symmetric reference, a no-minimization repack can fail to relieve clashes on the wild-type side and *invert* a site's ranking (e.g. a destabilizing mutation at +69 REU appearing as the top stabilizer at −375 REU; minimization corrects it to ≈ −5.5 REU). `min` is reliable and costs ~12 min for a whole-proteome single scan; `--protocol fast` keeps the old no-minimization behavior for quick screening only and its outputs/reports are labelled unreliable.
- `md_csv_generator` defaults to PAM250 matrix (matrix name is case-insensitive)
- PAM250 scoring data now read from `data/PAM250` file instead of a hardcoded function
- Receptor preparation (`prepare_receptor`) now uses `pdbfixer` + `openmm` for structure fixing and `mk_receptor` (meeko CLI) for PDBQT conversion, replacing AutoDockTools_py3
- Both `.pdb` and `.cif` receptor formats are accepted by `md_dock` and `prepare_receptor`
- README rewritten with badges, system requirements table, Quick Start examples, Python API section, CLI reference, and troubleshooting guide
- `read_config` returns typed values `(center: list[float], box_size: list[float], exhaustiveness: int, n_poses: int, n_poses_write: int, overwrite: bool)` instead of a 7-element string tuple
- **Breaking:** `md_mutate` regeneration flag renamed `--noappend` → `--no-append` with corrected semantics — output files are reused by default, and `--no-append` forces regeneration (the old flag's name, help, and default were mutually contradictory)
- **Breaking:** `md_vina_dock` / `vina_dock.py` now expose `--overwrite` / `--no-overwrite` (`argparse.BooleanOptionalAction`, default `overwrite=True`) matching the `vina_dock()` default; `dock_vina` emits the matching flag so the value reaches `write_poses()` correctly
- AutoSite auto-box sizing (`np_docking`) now tracks the cluster radius plus a small margin (`radius * 2 + 8 Å`) instead of a ≥100 Å floor that turned targeted docking into a whole-protein search
- `clean_pdb` gained an optional `keep_hetatm` parameter (default `False`, preserving the existing HETATM-stripping behavior)
- `docking_results.csv` is now written with a `sr,name,affinity` header row

### Removed
- Hardcoded `get_scfn_250()` and `get_scfn_1()` functions (~900 lines) from `mutation/Amino.py`
- Dependency on `AutoDockTools_py3` (git-only package from Valdes-Tresanco-MS)
- `requirements.txt` (consolidated into `pyproject.toml`)

### Fixed
- **`prepare_receptor` failed on every real (multi-chain) receptor** with `RDKit molecule has implicit Hs / has N fragments` — it mistakenly used meeko's *ligand* API (`MoleculePreparation`), which only handles single-fragment molecules. It now invokes meeko's proper receptor CLI (`mk_prepare_receptor.py`, the tool it was documented to use) after PDBFixer, correctly preparing multi-chain receptors. This is what unblocks real docking in `md_dock` / `md_quick`.
- `md_dock` wrote the docked pose to a file named `<rec>_<lig>_out.pdb` that actually contained SDF/MOL text (the raw multi-pose Vina output was overwritten in place by `vina_split`). The two artifacts are now separate files with honest extensions: `<rec>_<lig>_out.pdbqt` (raw multi-pose Vina output) and `<rec>_<lig>_out.sdf` (extracted best pose). `add_score_to_csv` derives the run name extension-agnostically (`<stem>` minus `_out`), so `docking_results.csv` is unchanged
- `md_mutate` on a `.cif` input: the pipeline now converts CIF → PDB (via `convert_cif_pdb`) before cleaning, instead of text-cleaning the CIF as if it were PDB — which produced a malformed/near-empty structure and broke every downstream step
- Windows file-descriptor leak in `prepare_receptor`: `tempfile.mkstemp` fd is now closed immediately with `os.close()` before the temp file is written, preventing `PermissionError` on cleanup
- `sort_csv` ignored the sort direction — `ascending` was hard-coded `True`, so `md_csv_sort -d` silently produced ascending output (now honors the `order`/`-a`/`-d` flag)
- `sort_csv` could not sort by column 0 (treated as "not provided" and dropped into an interactive `input()` prompt that hung in non-interactive use), and raised on string column indices from the CLI — now coerces the index to `int`, accepts column 0, and raises `MutationError` instead of prompting when no column is given
- `csv_generator` silently dropped the first residue (N-terminal of the first chain) from every enumerated CSV — an off-by-one that omitted a residue from all downstream ΔΔG and docking sets
- `csv_generator` raised `KeyError` and aborted the whole run on non-standard/modified residues (e.g. `MSE`, `HOH`); such residues are now skipped with a warning without corrupting serial numbering
- `clean_pdb` truncated multi-model / NMR structures at the first `END` marker; it now retains all models and emits a single terminal `END`
- Double- and triple-ddG `--append` "skip if exists" checks never fired, so re-runs always recomputed the (combinatorially expensive) double/triple ΔΔG steps even when complete, correct outputs already existed. The checks compared the CSV's line count against a *permutation* count (`permutations(num, 2/3)`), but the files hold *combination* rows plus a header — counts that can only coincide at n=2. The triple check was additionally broken by a filename mismatch (it looked for `<stem>_triple_ddg.csv` while the calculation writes `<stem>_clean_triple_ddg.csv`). Both now compare against the true expected line count (`combinations(...) + 1`) computed by reusing the calculation modules' own row-selection logic, and the triple output filename is passed through explicitly so the check and the write agree. Single-mutation steps were unaffected. Output filenames are unchanged.
- `read_pdb_file` referenced an undefined/stale `match` for non-`ATOM` lines (`NameError` / mis-parsing) and its regex never matched `HETATM` records despite allowing them; it now resets per line and parses both
- `calculate_geometric_center` / `calculate_radius` raised a bare `ZeroDivisionError` on structures with zero atoms; they now raise a clear `PDBFileError`
- `dock_vina` emitted a `--nooverwrite` flag that `vina_dock.py` did not define, breaking the `overwrite=False` path and inverting the `overwrite=True` path (see Changed)
- `vina_split` referenced an undefined `score` (`NameError`) when a Vina result line was absent, masking the real "no result" condition; it now raises a clear `DockingError` and parses affinities robustly (including scientific notation)
- `read_config` split on every `=`, raising `ValueError` for values containing `=`; now splits on the first `=` only
- `md_dock` produced an invalid `<name>.cifqt` PDBQT filename for `.cif` receptors (only `.pdb` inputs worked); the name is now derived with `Path(receptor).with_suffix(".pdbqt")`
- Hard-coded `python3` interpreter in the docking subprocess call replaced with `sys.executable`, fixing failures on Windows and in virtualenvs
- Broken error messages in `np_docking` that chained `.format(...)` onto an f-string, dropping the error detail; removed the dead `naisarg = np_docking` alias and fixed user-facing typos ("Easaies"→"Easiest", "ingoring"→"ignoring", "EOFE Error")

## [2.0.0] - 2026-02-10

### Added
- Multi-receptor × multi-ligand batch docking via `md_dock` / `np_docking.py`
- `vina_split` to extract best docking pose as SDF with embedded affinity score
- `add_score_to_csv` to aggregate docking affinities into a single CSV
- `read_config` to parse AutoDock Vina configuration files
- `dock_vina` subprocess wrapper for AutoDock Vina CLI
- `calculate_geometric_center` and `calculate_radius` for binding-site estimation
- `md_vina_dock` CLI entry point using the AutoDock Vina Python bindings
- Logger support across all modules
- `md_install_dependencies` script for guided PyRosetta installation
- Double- and triple-mutation ΔΔG combination commands (`md_ddg_double`, `md_ddg_triple`)
- `md_csv_sort` CLI for sorting any output CSV by column
- `openmm` and `pdbfixer` as explicit dependencies in `pyproject.toml`

### Changed
- Migrated packaging to `pyproject.toml` / hatchling build backend
- Receptor preparation pipeline updated to `pdbfixer` + `openmm` + `mk_receptor`

## [1.0.0] - 2024-09-08

### Added
- Initial release
- Single-, double-, and triple-point mutation prediction using PyRosetta
- ΔΔG scoring with PAM250 substitution matrix
- `md_mutate` pipeline: CIF → PDB → mutation CSV → ΔΔG → sorted output
- `md_csv_generator` to enumerate all possible single-residue substitutions
- `md_ddg_single` for per-mutation ΔΔG calculation
- `clean_pdb` utility to strip non-ATOM records from PDB files
- `convert_cif_pdb` utility using BioPython's MMCIFParser
- `Mutation` class for representing amino-acid substitutions
- `in_directory` context manager (workaround for Rosetta whitespace path bug)
- PAM250 matrix bundled in `data/PAM250`
- Sample data: `data/4QJR.cif` and `data/Ligand.sdf`

[Unreleased]: https://github.com/naisarg14/mutadock/compare/v2.4.0...HEAD
[2.4.0]: https://github.com/naisarg14/mutadock/compare/v2.2.2...v2.4.0
[2.0.0]: https://github.com/naisarg14/mutadock/compare/v1.0.0...v2.0.0
[1.0.0]: https://github.com/naisarg14/mutadock/releases/tag/v1.0.0
