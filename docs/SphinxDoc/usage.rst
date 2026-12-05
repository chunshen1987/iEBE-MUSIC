Usage
=====

Setting up jobs
---------------

After all the code packages are compiled, the user can go back to the root
directory of iEBE-MUSIC and setup simulations with the script
:code:`generate_jobs.py`.

One can type :code:`./generate_jobs.py -h` for help information

The iEBE-MUSIC framework uses openMP and MPI to releaze parallelization at
multiple levels to simulte event-by-event simulations. For example, if a
user wants to generate 1024 minimum bias events for Au+Au collisions
at 200 GeV, the :code:`-n` or :code:`--n_jobs` option will divide the total
number of events into n seperate jobs. If we take n = 64, then each job
will run 16 collision events. This number 16 needs to be set to the parameter
:code:`-n_hydro` or :code:`--n_hydro_per_job`. With these two parameters, the
users can set up the framework to simulation 1024 events in total. The n = 64
jobs will be launched on the Cluster as 64 independent jobs and run in a
parallel fashion. For the NERSC Clusters, a MPI job wrapper is provided such
that these 64 jobs are launched inside the MPI with only one big job request
in the job submission system. In each job, the :code:`-n_hydro` events will
be run in a sequential manner. If there are plenty of CPU available on the
cluster, for example on Open Science Grid, we recommend to set
:code:`-n_hydro` to 1 to maximally parallize in the collision event direction.

In each job, the user can use openMP to speed up the 3D hydrodynamic
simulations. The number of openMP threads can be set using the parameter
:code:`-n_th` or :code:`--n_threads`. Set :code:`-n_transport` or
:code:`--n_transport_per_hydro` to run that many single-threaded iSS workers
in parallel after each hydrodynamic event. Matching :code:`-n_transport` to
:code:`-n_th` uses all the threads allocated to the hydrodynamic simulation.
New jobs stage each worker in :code:`Trasport_ev_<worker>` and write its
particle samples to the :code:`transport_results` subdirectory. The former
:code:`-n_urqmd` and :code:`--n_urqmd_per_hydro` options remain aliases.

When MUSIC runs on a GPU, add :code:`--pipeline_hydro` to overlap the GPU and
CPU work of a job. While iSS and the afterburner process event k, the job
runs the initial state, KoMPoST, and MUSIC of event k+1, at most one event
ahead. These look-ahead stages use :code:`--hydro_threads` OpenMP threads
(default 1). MUSIC still runs its freeze-out surface search on the CPU.
MUSIC also computes the optional thermal photons and dileptons during the
hydrodynamic evolution. The other threads run the transport workers and spin.
:code:`generate_jobs.py` raises :code:`-n_th` to at least
:code:`-n_transport` plus :code:`--hydro_threads`. The container generators
use :code:`-n_th` minus :code:`--hydro_threads` transport workers. The
overlap only pays off with several events per job (:code:`-n_hydro`, or
:code:`-nev` for the standalone OSG generator). Container images that
predate the option run the events in sequence with all threads.

With 3D-Glauber events generated in the job (database :code:`self`), the
event ID selects the 1% centrality bin, and :code:`--pipeline_hydro`
changes the mapping. Sequential jobs alternate central and peripheral bins
(IDs 0, 1, 2 give 0%, 90%, 10%) to balance the work of MPI jobs. Pipelined
jobs step through adjacent bins, so the next event's hydro takes about as
long as the current event's transport. IDs 0–9 give 0–9% and IDs 10–19
give 90–99%; successive blocks of ten still alternate central and
peripheral deciles. Both mappings cover every 1% bin once per 100
consecutive event IDs. Use whole blocks of 100 IDs for minimum-bias
samples; smaller pipelined campaigns are concentrated in a few deciles.
An event ID keeps its seeds in both modes but gets a different centrality
bin. Other initial states give the same events in both modes.

With the default ``control_dict['afterburner_type'] = 'UrQMD'``, each sampler
worker runs hadronic transport inside iSS with ``afterburner_type = 1`` and
``run_urqmd_in_memory = 1`` in its sampler input. With ``'decay'``, iSS performs
resonance decays with both settings set to ``0``.

Set ``control_dict['afterburner_type'] = 'SMASH'`` for in-memory SMASH
transport. The generator sets the iSS backend to ``2``, enables
``run_smash_in_memory``, disables ``run_urqmd_in_memory``, and selects
binary output with toolkit ``read_in_mode = 9``. When no MUSIC EOS is
specified, it selects the SMASH-compatible hotQCD EOS ``91``. An explicit
``EOS_to_use = 9`` triggers a warning and is replaced with ``91``. Existing
installations can fetch the EOS 91 table with
``bash codes/MUSIC_code/EOS/download_hotQCD.sh SMASH_binary`` from the
repository root.

Set ``control_dict['afterburner_type'] = 'JAM'`` to use the JAM2 backend
with an iSS build that has ``ISS_ENABLE_JAM=ON``. The generator selects
``afterburner_type = 3`` and enables ``run_jam_in_memory``. Like the other
afterburners, JAM keeps ``regulateEOS`` and uses iSS's JAM HRG tables
(MUSIC EOS 9 and 91 always turn the regulation on). JAM supports binary
and gzip output. Set ``jam_duration`` and ``jam_max_step`` in fm/c through
``iss_dict``. By default ``jam_seed = -1`` inherits the resolved iSS seed.
JAM analysis uses the iSS JAM particle table and requires
``resonance_weak_feed_down_flag = 0``.

Set ``control_dict['afterburner_nIter']`` to the number of iSS invocations
per worker. The default of ``1`` runs iSS once per worker.

For UrQMD and decay, ``iss_dict`` enables ``use_binary_format`` by default and
the toolkit uses ``read_in_mode = 9``. To use gzip output for those workflows,
set ``use_gzip_format = 1`` and ``use_binary_format = 0`` in ``iss_dict``.
The toolkit then uses ``read_in_mode = 10``. Job generation requires exactly
one of these formats and reports conflicting flags before publishing any jobs.

After setting up jobs, one can use the script :code:`submit_all_jobs.sh` to
submit all the jobs to cluster. On NERSC, the job submission script will be
generated at the work_folder. One can go to that directory and submit the job
using slurm command.


Collecting results after simulations
------------------------------------

After the all simulations finish, the framework will save the
particle spectra, flow Q_n vectors, multiparticle correlations (optional)
in a hdf5 file for every event. These results are analyzed by the code
package, :code:`hadronic_afterburner_toolkit`. Please see the code readme
for details about the analysis. Then the users can use a script
:code:`collect_events.sh` to combine all the hdf5 file from inidividual
event into one database. With the API provided by h5py, the users can
easily access the results for every event.

To perform event averaging, one can use the provided python script
:code:`average_event_spvn_h5.py`. This script will output the final event
averaged results in ascii format for users to make plots. If one needs to
perform centrality selection and event averging, there is an integrated
python script :code:`average_event_spvn_h5_minimumbias.py` provided by
the :code:`hadronic_afterburner_toolkit` package. The user can find this
script under :code:`codes/hadronic_afterburner_toolkit_code/ebe_scripts/`

Additional information can be saved by setting options in the user's
parameter_dict file. In the :code:`control_dict` the options,

- :code:`save_ipglasma_results`

  This boolean decides to save the initial condition from IPGlasma

- :code:`save_kompost_results`

  This boolean decides whether to save the T^{\mu\nu} tensor at the
  starting time of hydrodynamics for the IPGlasma+KoMPoST running mode

- :code:`save_hydro_surfaces`

  This boolean decides to save the particlization hyper-surface

- :code:`save_UrQMD_files`

  Save the final-state particle list after the configured afterburner finishes.


Data generation for Bayesian Analysis
-------------------------------------

In additional to the user defined parameter_dict file, he can provide an
additional parameter file to change a small set of parameters that will be
used for Bayesian analysis. This is acheived by pass the parameter file
with :code:`-b` or :code:`--bayes_file` option in the :code:`generate_jobs.py`.

