# Baryon rest mass: 3D-Glauber `50405a1` and MUSIC `8e7bfa0`

## Scope

This update pins two package revisions in `codes/get_code_packages.sh`:

- 3dMCGlauber moves from `7ad59b4` to
  [`50405a1`](https://github.com/chunshen1987/3dMCGlauber/commit/50405a1939869d6cef58f2b6ca86797d19285171)
  ("Give baryon charges a rest mass in the energy profiles").
- MUSIC moves from `cde110b` to
  [`8e7bfa0`](https://github.com/MUSIC-fluid/MUSIC/commit/8e7bfa0e19d204d305b82cdd56ba7ed3db2e82e3)
  ("Give string baryon charges a rest mass in the strings source").

Each revision is one commit after the previous pin. The note also covers the
new inputs in `config/parameters_dict_master.py`.

## Upstream changes (code reading)

With `useQuarks=1` and `FSBaryonFluctStringBreaking=1`, a string's baryon
charge sits at its own `eta_s_baryon` and `y_baryon`. This can be far from
the string's energy. As a result, baryon number can land in cells with less
energy than about m_N per baryon. Both packages now offer the same opt-in
fix. A baryon charge B at rapidity y_B takes up to |B| m cosh(y_B) of its
own string row's energy. It takes this first from the remnant at its end,
then from the string, then from the other remnant. The energy is deposited
at the baryon's eta_s, at the string's transverse position there. No energy
is borrowed from other rows, so each row's total energy is unchanged.

- **3dMCGlauber**: new input `baryon_rest_mass` (GeV, default 0 = off). It
  affects only the `MakeDensity` energy profiles: the 1D, 2D, and 3D
  densities and the eccentricity and initial-state estimators. The string
  files read by MUSIC are not changed. `baryon_rest_mass` is excluded from
  the minimum-bias `Nstrings` table key (`minBiasTableParameters` in
  `src/EventGenerator.cpp`), so cached tables stay valid.
- **MUSIC**: new input `string_baryon_rest_mass` (GeV, default 0 = off), used
  for `Initial_profile` 13 and 131 on both the CPU and device paths. For
  m > 0, the rhoB source moves from the string ends to the string's
  transverse position at the baryon's eta_s. The event `total_energy` and
  `net_Pz` stay as they are: the string energy fit now targets the totals
  minus what the remnants and baryons deposit. MUSIC requires the value
  to be >= 0 and writes it to its parameter record as
  `stringBaryonRestMass`.

The upstream notes (`doc/2026-12-05-baryon-rest-mass.md` in 3dMCGlauber and
`doc/string_baryon_rest_mass.md` in MUSIC) give the size of the problem. In
Au+Au at 7.7–200 GeV, about 2 % of the baryon number is in cells with
M < m_N n_B. In p+p at 200 GeV the share is about 17 %. These are
upstream results and were not reproduced here.

## Changes in iEBE-MUSIC

- `codes/get_code_packages.sh`: new pins for both packages.
- `config/parameters_dict_master.py`:
  - `mcglauber_dict['baryon_rest_mass'] = 0.`
  - `music_dict['string_baryon_rest_mass'] = 0.`
  - The `music_dict` header now names the pinned MUSIC `8e7bfa0`.

Both defaults are the upstream defaults (off), so runs with existing
parameter files, including the published `config/arXiv_*` sets, are
unchanged. To use the fix, set both inputs to the same value (for example
0.938 GeV). Then the 3D-Glauber estimators match what MUSIC deposits. The two
values are not linked automatically.

## Checks

- `bash -n codes/get_code_packages.sh` passes.
- `update_parameters_dict` with `initial_state_type = "3DMCGlauber_dynamical"`,
  followed by `output_parameters_to_files` into a scratch folder, writes
  `baryon_rest_mass  0.0` to `model_parameters/3dMCGlauber/input` and
  `string_baryon_rest_mass  0.0` to `model_parameters/MUSIC/music_input_mode_2`.
- `yapf --diff config/parameters_dict_master.py` reports the same number of
  lines before and after the edit, so the edit adds no formatting changes.
- Code reading confirmed that both upstream commits add only these inputs,
  that the defaults are 0, and that the string file format is unchanged.

Not done here: neither package was fetched through `get_code_packages.sh`,
built, or run, and no event was simulated with m > 0. A fixed-seed
3D-Glauber + MUSIC run with m = 0 should match the previous pins. That run
and an ensemble check with m > 0 need the compiled packages.
