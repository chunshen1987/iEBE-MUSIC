# iEBE-MUSIC
This is a repository is an overarching numerical framework for event-by-event simulations of relativistic heavy-ion collisions.

If you have any questions, please email to the iEBE-MUSIC google groups, iebe-music@googlegroups.com

## Setup & Ingradients:
All the code packages can be downloaded from online git repositories. Please use `codes/get_code_packages.sh` to download the code packages and `codes/compile_code_packages.sh` to compile all the packages before event-by-event simulations.

Initial conditions:

- [IPGlasma](https://github.com/schenke/ipglasma)
- [3DMCGlauber](https://github.com/chunshen1987/3dMCGlauber): a 3D Monte-Carlo Glauber model for heavy-ion collisions

Pre-equilibrium evolution:

- [KoMPoST](https://github.com/KMPST/KoMPoST)

Hydrodynamics:

- [MUSIC](https://github.com/MUSIC-fluid/MUSIC)

Particlization & hadronic transport:

- [iSS](https://github.com/chunshen1987/iSS) + [UrQMD](https://Chunshen1987@bitbucket.org/Chunshen1987/urqmd_afterburner.git)

## Usage:

type `./generate_jobs.py -h` for help information

## Parameters:
Users can pass model parameters through a python script `parameters_dict_user.py`. It contains multiple dictionaries, which are related to each code module inside the iEBE-MUSIC framework. This script will update the master parameters dictionaries in `config/parameters_dict_master.py`. One can read `config/parameters_dict_master.py` for all the available parameters options for each module. If a user want to modify any parameters, he can add it in the `parameters_dict_user.py`.

The dictionaries of the modules in `parameters_dict_user.py` may also set parameters that the master does not have; they are passed to the module as they are. `control_dict` holds the parameters of the framework, so it may only set those of the master.

A parameter file (`-b`, e.g. a design point of a Bayesian analysis) has one `name value` per line, and can only set parameters that `parameters_dict_user.py` sets. To vary a parameter, set it in the user dictionary too, e.g. with its default value. A name that the user dictionary does not set, e.g. a misspelled one, stops the job generation, and so does a `control_dict` parameter.

Some settings follow from others, because KoMPoST and MUSIC take the grid and the time of their initial condition from their own parameters, not from the files they read:
- **IPGlasma events generated in the job:** KoMPoST's grid (`EventInput`) and `tIn` follow from `LOutput`, `sizeOutput` and `maxTime` of IPGlasma. Without KoMPoST, MUSIC's `Initial_time_tau_0` follows from `maxTime`.
- **With KoMPoST:** MUSIC's `Initial_time_tau_0` follows from `tOut`, with `s_factor` 1.
- **Setting them anyway:** a design point that changes e.g. `maxTime` moves the settings that follow from it. The user dictionary or a parameter file may still set such a setting, but only to the value that follows; any other value stops the job generation. `inverseQsForMaxTime` must be 0, since KoMPoST and MUSIC start all events at the same time.
- **Pre-generated IPGlasma events:** their `maxTime` is not known when the jobs are generated, so `Initial_time_tau_0` (without KoMPoST) or `tIn` (with KoMPoST) has to be set to it in the user dictionary.

#### initial_dict
The `initial_dict` dictionary specify the type of the initial condition to use,

- IPGlasma
- 3DMCGlauber

For the IPGlasma initial condition, the user needs to specify the HDF5 database filename. 

For the 3DMCGlauber initial condition,

1. If `database_name : "self"`, initial condition will be generated on the fly with the rest part of the simulations.

2. If `database_name : database_file`, the code package will use the pre-generated initial coniditions stored in the database (HDF5).

With MUSIC's `Initial_profile 132`, every hydro event starts from an event-averaged string source. 3DMCGlauber averages `averaged_source_nev` events (`mcglauber_dict`, default 1000) of one centrality class, and its string source settings are set from MUSIC's. With `database_name : "self"`, job k (the job whose first event is k × `n_hydro`) uses the class k mod 10 of 0-5, 5-10, 10-20, ..., 80-90%, so 10 jobs cover all classes. To use other classes, list them as `[cenMin, cenMax]` bins in `control_dict`, for example `'averaged_source_centrality_bins': [[0, 20], [20, 40], [0, 5], [5, 10]]`; job k then uses bin k mod (number of bins). The bins may overlap or leave gaps. A bin without 0 ≤ `cenMin` < `cenMax` ≤ 100 stops job generation with an error. The generated job script passes the list to the driver as `--centrality_bins=0:20,20:40,0:5,5:10`. On OSG, 10 jobs of 10 events each (`-n 10 -n_hydro 10` with `generate_singularity_jobs.py -c OSG`, or `-n 10 -nev 10` with `Cluster_supports/OSG/generate_submission_script.py`) give 10 events in each class. With `database_name : "fixCentrality"`, the class is `cenMin`-`cenMax`. The centrality cut of every 3DMCGlauber event generated in the job is stored in the attributes `centrality`, `centrality_min` and `centrality_max` of its group in the HDF5 results, together with `n_averaged_events` for an averaged source. See [docs/2026-12-26-event-averaged-source-workflow.md](docs/2026-12-26-event-averaged-source-workflow.md).

#### music_dict
The `music_dict` has all the parameters to run MUSIC for (3+1)D hydrodynamic simulations. 

    'Initial_profile': 9,  for IPGlasma initial condition
        - 9: IPGlasma (full Tmunu),
        - 91: e and u^\mu,
        - 92: e only,
        - 93: e, u^\mu, and pi^\munu
    'Initial_profile': 13,  for 3D MCGlauber initial condition
        - 13: 3D MCGlauber initial condition with dynamical initialization,
        - 131: 3D MCGlauber initial condition with instantaneous initialization
        - 132: event-averaged 3D MCGlauber string source, deposited at Initial_time_tau_0 on the grid of the source file

## Settings on NERSC:

The clusters on NERSC does not use utf-8 as default. To run the script properly, one needs to add the following commands in the ~/.bashrc.ext file,

```
export PYTHONIOENCODING=utf-8
export LC_CTYPE=en_US.UTF8
```

## Running on Roihu (CSC)

Roihu runs the iEBE-MUSIC container with Apptainer, as a Slurm job array or, for campaigns over many design points, with HyperQueue on full nodes; see [Cluster_supports/Roihu/README.md](Cluster_supports/Roihu/README.md).

## Docker Support

The iEBE-MUSIC has its official docker image on docker hub [iebe-music](https://hub.docker.com/r/chunshen1987/iebe-music).

## Coding Style

We use YAPF to impose coding format for the python scripts. Before every commit, please use

    yapf -i filename.py

to apply the uniformed format to the source code files
