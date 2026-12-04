# Working in iEBE-MUSIC

iEBE-MUSIC is a theoretical and computational nuclear physics framework for event-by-event simulations of relativistic heavy-ion collisions. It connects initial-state models, pre-equilibrium evolution, relativistic hydrodynamics, particlization, hadronic transport, and observable analysis for comparisons with high-energy collider experiments at RHIC and the LHC.

## Repository map

- `generate_jobs.py` creates per-job directories and stage scripts. `generate_singularity_jobs.py` handles container-based job generation. Read the relevant generator and `Cluster_supports/` wrapper when changing launch arguments, exit codes, output paths, or checkpoint behavior.
- `codes/hydro_plus_transport_driver.py` runs the per-event workflow. Follow the full handoff from IPGlasma or 3DMCGlauber through optional KoMPoST, MUSIC, iSS, the configured afterburner, and the hadronic analysis toolkit. Check optional photon and polarization paths when affected.
- `config/parameters_dict_master.py` defines defaults, parameter overrides, and derived settings. Published parameter sets live under `config/arXiv_*`. Preserve their reproducibility when changing defaults or parameter semantics.
- `utilities/` contains event database and result collection tools. `analysisKit/` contains observable analysis. `docs/SphinxDoc/` contains user documentation.
- `codes/get_code_packages.sh` pins external physics code revisions. `codes/compile_code_packages.sh` builds the packages and stages runtime files. Both are run from `codes/` and can replace existing local package or build directories. See `.github/workflows/BuildTest.yml` for the build sequence and system dependencies.

## Scientific correctness and reproducibility

- Trace quantities across executable and file boundaries. Check units, coordinate systems, proper-time and grid conventions, tensor components, array ordering, and headers against the producer and consumer. Distinguish rapidity `y`, pseudorapidity `eta`, and space-time rapidity `eta_s` where relevant.
- Keep event IDs, random seeds, initial conditions, surfaces, and particle samples associated through parallel execution, retries, and checkpoint restore. When changing stochastic logic, record the seed strategy and distinguish independent hydro events from oversamples of the same event.
- Preserve physical defaults, parameter mappings, HDF5 schemas, and observable definitions unless the task calls for a change. Document any intended change in units, normalization, numerical precision, or data compatibility.
- When comparing with collider measurements, record the collision system and `sqrt(s_NN)`, experiment and data reference, centrality definition, kinematic cuts, event and particle weighting, observable method, and uncertainty treatment as applicable. Match acceptance and observable definitions before interpreting a discrepancy.
- Record enough provenance to reproduce numerical results. Include the repository and relevant external revisions, parameter files and overrides, input dataset identifiers, seed or event range, and any compiler or runtime settings that affect the result.

## Validation

- Start with the smallest check that exercises the changed behavior. Use temporary job folders, synthetic HDF5 fixtures, or stub executables for file handoffs and failure paths. Use a small fixed-seed run when checking executable integration. Use an ensemble with stated tolerances and uncertainties when checking a stochastic physics result.
- For numerical changes, choose checks relevant to the calculation, such as conservation laws, symmetries, limiting cases, grid or timestep convergence, and comparison with a suitable reference. State the tolerance and the reason for it when reporting agreement.
- For workflow changes, exercise the normal generated entry point when available. Check exit status propagation, required output contents, and restart behavior. Test missing or partial artifacts when the change affects recovery or packaging.
- Follow the repository’s YAPF style for Python and limit formatting to affected files. Report which checks ran and which require external packages, datasets, or cluster resources.

## Investigation reports

- Save a Markdown summary of every investigation under `docs/` before closing the task. Use a descriptive filename such as `docs/YYYY-MM-DD-short-topic.md`. Update the existing report when continuing the same investigation.
- Update `docs/README.md` in the same change whenever a Markdown note under `docs/` is added, materially revised, renamed, or removed. Keep one short summary and relative link per note.
- Include the scope, main findings, source paths or references, checks performed, and remaining uncertainties. Include reproduction details and scientific provenance when relevant. Distinguish demonstrated results from code-reading inferences and proposed changes.
- Link the report in the final response. Keep large event outputs and temporary fixtures out of the repository.

## Git commits

- Give each commit a concise subject and a brief summary of the main changes in the message body.
- For AI-written commits, name the agent on the final line of the message body after the summary, for example `AI agent: OpenAI Codex`.
