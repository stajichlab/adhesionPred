# Structure and search data on the HPCC: where files go and how agents coordinate

Draft, 2026-12-01, for the owner's decision. Nothing in this note has been applied to the cluster. It was written from read-only listings of `/srv/projects/db`, `/bigdata/stajichlab/shared/projects/ProteinStructureTools` (its README and `docs/env-rebuild-plan.md`) and the adhesionPred work folder.

## What exists today

| Resource | Where | State |
|---|---|---|
| Foldseek databases, staff-installed | `/srv/projects/db/foldseek`: `afproteome` (AlphaFold proteomes, version file `v6`), `cath` (`v4.3.0`), `pdb` (a PDB100 tar, checksum in `pdb.version`), each with `.version` and `.source` files; dated 2026-11-11 | read-only, owner pkgadmin |
| AlphaFold 2 and AlphaFold 3 genetic databases and parameters | `/srv/projects/db/alphafold/{2.1.2, 2.3.0, 3.0.0, 3.0.0_11122024}` | read-only, pkgadmin |
| Boltz-2 and ESM weights | `/srv/projects/db/boltz`, `/srv/projects/db/esm` (ESMFold2 weights, 25 GB) | read-only, pkgadmin |
| Modules | `pixi/0.71.3`, `apptainer/1.4.5`, `apptainer/1.5.3`, `singularity/3.9.3` and `singularity-ce/4.3.2`, `esm/2.0.0`, `esm/3.5.0`, `foldseek/10-941cd33` (CPU and GPU) | staff |
| Tools, environments, Hugging Face cache, docs | `/bigdata/stajichlab/shared/projects/ProteinStructureTools` (README, `cache/huggingface` 31 GB, `envs/esmfold-torch28` placeholder, `docs/env-rebuild-plan.md`, `logs`); declared a planned home, mostly not yet populated | group folder, the owner decides deletions |
| ESMFold and AF3 scripts, the 15 GB `esmfold-torch28` environment | `/bigdata/stajichlab/jstajich/envs/esmfold-torch28` and the Mucor project (`MorenoLab/Mucor_genomes/analysis/effectors`) | working, not yet moved; plan to rebuild with pixi |
| A second copy of Foldseek data | `/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/foldseek_db`: `pdb`, `pdb_clu`, `pdb_ca` and `afdb/afdb_swissprot` (AlphaFold Swiss-Prot, 1.3 GB with the CA database), downloaded 2026-09-29 for the cross-clade search | duplicates `/srv` `pdb`; `afdb_swissprot` exists nowhere else |
| IDPFold (a diffusion model for IDP ensembles) | `_workdir/idpfold` in the adhesionPred folder: a pixi environment (Python 3.10, torch 2.0.1, A100 only) | being built; not yet tested on a GPU |

## Problems this causes

- Two projects download and keep their own Foldseek databases (a duplicate `pdb`, a private `afdb_swissprot`).
- Environments pin different torch versions: the shared ESMFold environment uses torch 2.8.0 with CUDA 12.8 (reaches Blackwell GPUs); IDPFold's published pins are torch 2.0.1 with CUDA 11.7 (A100 only). Two incompatible stacks on one cluster is fine only if each is labelled with the GPU types it supports.
- There is no list of which database version a given result used.
- Agents working in parallel can build the same thing twice or overwrite each other.

## Proposed layout (one place per kind of file)

1. **Reference databases: `/srv/projects/db/<tool>/`, installed by pkgadmin, read-only, versioned.** Keep the existing flat Foldseek convention (database files plus `<db>.version` and `<db>.source`) instead of reorganising it. Ask pkgadmin to add what is missing and shared: `afdb_swissprot` (what the cross-clade search used) and, if the group wants broad structure searches, an AlphaFold clustered set and ProstT5 weights (check `foldseek databases` for the current names and sizes first, because some are tens to hundreds of GB). Every addition comes with its download command and checksum in the request, so it can be repeated.
2. **Tools, environments, model caches, how-to docs: `ProteinStructureTools`.** One pixi environment per tool family under `envs/<name>/` with its `pixi.toml` and `pixi.lock`, a note of the GPU types it supports, and the model cache under `cache/`. IDPFold would be `envs/idpfold/`, its checkpoint under `cache/idpfold/`. Optional Apptainer images (module `apptainer`) are built from the lock files only when many people need them; the shared `.sif` cache `/bigdata/stajichlab/shared/singularity_cache` already exists for that.
3. **Per-project outputs and scratch work: the project folder** (for example `_workdir/<name>` in a project), never databases and never weights.
4. **Weights with usage terms** (AlphaFold 3 parameters in particular): check the terms before placing a copy in a shared location. Do not copy them into a group folder on assumption.

## A manifest so versions are traceable

`ProteinStructureTools/docs/DATA_MANIFEST.tsv`, one row per database, environment or weight set: name, path, release or version, source URL, date installed, size and checksum, who installed it, tools and projects that use it, notes. A project that publishes a result records the manifest rows it used in its provenance file, as the cross-clade search already does for its Foldseek version.

## How agents and people avoid colliding

- A short append-only `docs/CHANGELOG.md` and a `docs/CLAIMS.md` in `ProteinStructureTools`: before building or downloading anything, read the manifest, then add a one-line claim (who, what, target path, date, status). When it finishes, move the line to the changelog and add the manifest row.
- The existing rules in its README stay: no deletions under `/bigdata/stajichlab/shared`, nothing written outside that folder, `$SCRATCH` or one's own project folder, GPU type named in every `--gres`, weights fetched on the login node first.
- Pins: one environment per tool family; a project pins a git tag or a lock file hash, not "latest".
- A GPU probe result (does this environment really run on that card type) is recorded in `docs/` once per environment and card type; an environment is not called working without it.

## Decisions for the owner

1. Is the three-way split (`/srv/projects/db`, `ProteinStructureTools`, project folders) what you want?
2. Which Foldseek databases should pkgadmin add, and who writes the request? I can draft it with the exact commands.
3. May I add `docs/DATA_MANIFEST.tsv`, `CLAIMS.md` and `CHANGELOG.md` to `ProteinStructureTools`, and move the adhesionPred `foldseek_db` copies out once `afdb_swissprot` is in `/srv`? (Deleting the duplicates is your call.)
4. How do I reach the other agent? The shared README names the Mucor effector project as its origin; the changelog and claims files above are the only channel I can offer it from here.
5. Should IDPFold's environment move to `ProteinStructureTools/envs/idpfold` after it passes a GPU test, and should we try it under torch 2.8 so it also runs on Blackwell cards?
