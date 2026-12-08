# Charge rest masses: 3D-Glauber and MUSIC pins

Pinned by this note: 3D-Glauber `a8e03f6`, MUSIC `6cfa020` (see the update
on 2026-12-06 at the end). The sections before it cover the baryon rest
mass (3D-Glauber `50405a1`, MUSIC `8e7bfa0`). MUSIC has since moved to
`7fbf23c`, which keeps the charge rest mass inputs; see
[MUSIC in-memory photon emission](2026-12-04-music-in-memory-photon-emission.md).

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

## Update 2026-12-06: electric charge rest mass

The pins move again:

- 3dMCGlauber goes from `50405a1` to
  [`a8e03f6`](https://github.com/chunshen1987/3dMCGlauber/commit/a8e03f6e200004b59fd349a70a9cde05de3ef9c2)
  on `main`. It includes `4331ffa` ("Give electric charges a rest mass in the
  energy profiles") and a documentation commit.
- MUSIC goes from `8e7bfa0` to
  [`6cfa020`](https://github.com/MUSIC-fluid/MUSIC/commit/6cfa0205b32b7a8b0cf9acd984c09effe9651ce1)
  on `gpu` ("Give string electric charges a rest mass in the strings
  source").

### Upstream changes (code reading)

This applies the baryon scheme to electric charges. A charge Q takes up to
|Q| m_Q cosh(y_Q) of its row's energy, after the baryons have taken theirs
and from what is left of the row. The order is the same: the remnant at its
end, then the string, then the other remnant. The energy is deposited at
the charge's `eta_s_Qe` on the string. String files give only `eta_s_Qe`,
so both packages get y_Q by inverting 3D-Glauber's linear map between the
string ends, clamped to [y_l, y_r]. Upstream recommends m_Q = m_pi = 0.1396
GeV as the physical minimum.

- **3dMCGlauber**: new input `electric_charge_rest_mass` (GeV, default 0 =
  off). Like `baryon_rest_mass`, it affects only the `MakeDensity` profiles
  and estimators and is excluded from the minimum-bias table key. Upstream
  reports that, with the input absent, all 13 output files are bit-identical
  to `50405a1`.
- **MUSIC**: new input `string_charge_rest_mass` (GeV, default 0 = off) for
  `Initial_profile` 13 and 131, on both CPU and device. It must be >= 0. It
  has no effect with `use_rhoQS_to_rhoB_ratios = 1`, because then the
  charge source follows the baryon source. With m_Q > 0, the rhoQ source
  moves from the string ends onto the string. Upstream reports that the
  off runs are byte-identical to the previous revision.

The upstream notes are `doc/2026-12-06-electric-charge-rest-mass.md`
(3dMCGlauber) and `doc/string_charge_rest_mass.md` (MUSIC). They report
that at most 0.2 % of |Q| in Au+Au sits in cells with M < m_pi |n_Q|. In
p+p with `FSElectricQFluctStringBreaking=1`, it is 17 % of the charge on
strings. These results were not reproduced here.

### Changes in iEBE-MUSIC

- `codes/get_code_packages.sh`: new pins.
- `config/parameters_dict_master.py`:
  - `mcglauber_dict['electric_charge_rest_mass'] = 0.`
  - `music_dict['string_charge_rest_mass'] = 0.`
  - The `music_dict` header names MUSIC `6cfa020`.

The defaults are off, so default runs and the `config/arXiv_*` sets are
unchanged. As with the baryons, set the two inputs to the same value when
using them. The values are not linked automatically.

### Checks

- `bash -n codes/get_code_packages.sh` passes. `git branch -r --contains`
  shows that both pinned commits are on the upstream branches (3dMCGlauber
  `main`, MUSIC `gpu`). `get_pinned` fetches by hash in either case.
- Generating parameter files for `3DMCGlauber_dynamical` as above writes
  `electric_charge_rest_mass  0.0` to the 3dMCGlauber input and
  `string_charge_rest_mass  0.0` to `music_input_mode_2`, next to the
  baryon inputs.
- The YAPF diff size of `config/parameters_dict_master.py` is unchanged
  (202 lines), and no added line is longer than 80 characters.

Not done here: neither package was built or run. The fixed-seed comparison
with the inputs off and an ensemble check with them on are still to do.
