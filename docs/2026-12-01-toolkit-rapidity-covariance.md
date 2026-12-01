# Optional rapidity covariance output

The package downloader now pins the hadronic afterburner toolkit to `fc4a1c6ec2c3c8e658e2f033adf6afcc56cd4af2`, up from `bd15f0283bcc835a89271bfa2b8ab0d1c6382234`. The update has two commits. One makes the rapidity covariance output opt-in and the other adds an upstream unit-test workflow. [Package pin](../codes/get_code_packages.sh) · [Toolkit revision](https://github.com/chunshen1987/hadronic_afterburner_toolkit/commit/fc4a1c6ec2c3c8e658e2f033adf6afcc56cd4af2)

- The new toolkit parameter `output_rapidity_covariance` is in `hadronic_afterburner_toolkit_dict` with the upstream default 0. It can be set in a parameter file. It takes effect only with `rapidity_distribution = 1`. [Master dictionary](../config/parameters_dict_master.py)
- It is the only entry of the pinned `parameters.dat` that the dictionary did not have. Existing framework defaults that differ from that file, such as `pT_min`, `ecoOutput`, and `read_in_mode`, were kept. `number_of_mixed_events` is no longer in the toolkit file or read by the code, and was kept for existing parameter files.
- **Data compatibility.** New event archives no longer contain `particle_*_dNdy_covMatrix.dat` and `particle_*_dNdeta_covMatrix.dat` by default. Set the parameter to 1 to keep them, including when reproducing earlier parameter sets that need them. Nothing in this repository reads these files, and they are not among the required analysis files.

## Validation

- Built both revisions on macOS with `-Dlink_with_lib=OFF`. Ran each with the framework's default `parameters.dat` on the same synthetic sample (NumPy seed 5, 40 events of 300 particles, binary mode 9), with HBT disabled.
- By default the new revision wrote 90 files and the old one 107. The 17 missing files are the covariance matrices, and the other 90 are byte-identical. With `output_rapidity_covariance=1` on the command line, all 107 files are byte-identical. The matrices make up 17.5 MB of 20.3 MB of text output for this sample.
- All 64 framework tests pass on macOS, and `bash -n` passes for the downloader.
- The upstream unit-test workflow for this revision is reported as successful on GitHub. It was not run locally, because googletest is not installed.

## Limits

No full workflow, container build, or download with `get_code_packages.sh` was run, and HBT was not compared. Toolkit builds of the previous revision ignore the parameter and always write the matrices with `rapidity_distribution = 1`.
