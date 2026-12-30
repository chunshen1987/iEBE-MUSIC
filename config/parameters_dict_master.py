#!/usr/bin/env python3
"""
    This script contains all the default parameters in the iEBE-MUSIC package.
"""

from os import path, makedirs
import importlib.util
import sys
import shutil
import argparse

# control parameters
control_dict = {
    'walltime': "10:00:00",  # walltime to run
    'initial_state_type':
        "3DMCGlauber_dynamical",  # options: IPGlasma, IPGlasma+KoMPoST,
    #          3DMCGlauber_dynamical, 3DMCGlauber_consttau
    'afterburner_type': "UrQMD",  # options: UrQMD, SMASH, JAM, decay
    'afterburner_nIter': 1,  # number of iSS invocations per afterburner worker
    'save_ipglasma_results': False,  # flag to save IPGlasma results
    'save_kompost_results': False,  # flag to save kompost results
    'save_hydro_surfaces': False,  # flag to save hydro surfaces
    'save_UrQMD_files': False,  # flag to save UrQMD files
    'compute_photon_emission':
        False,  # flag to compute EM radiation from hydrodynamic medium
    'compute_polarization': False,  # flag to save spin polarization results
    # centrality bins [cenMin, cenMax] (%) that the jobs loop through with
    # MUSIC's Initial_profile 132 and 3DMCGlauber database_name self, e.g.
    # [[0, 20], [20, 40], [0, 5]]; they may overlap.
    # None: 0-5, 5-10, 10-20, 20-30, ..., 80-90
    'averaged_source_centrality_bins': None,
    'EOSType': 0,
    'EOSId': 0,
    'EOSFileName': "EoS.pkl",
    'debugFlag': False,
    'usePosteriorParameters': False,
    'PosteriorChainFilePath': "config/arXiv_2408.00537",
    'PosteriorParamSet': 0,  # -1: choose randoomly
    'PosteriorParamSetFlag': 0,  # 0: choose from sorted chain
    # 1: choose from parameter clusters
}

# IPGlasma (input keys of IP-Glasma 2.0, in the order of its parameter table;
# keys whose feature is switched off are accepted and ignored by IP-Glasma)
ipglasma_dict = {
    'type': "self",  # minimumbias or fixed (pre-generated)
    # self (generate on the fly)

    # path for the database file (for type == minimumbias or fixed)
    'database_name_pattern': "IPGlasma_database/AuAu_C{0:s}.h5",

    # all parameters below are for (type == self)
    'runEvolution': 1,  # 1: evolve the glasma to maxTime
    'size': 800,  # number of grid points of IP-Glasma computation
    'L': 30.,  # grid size in the transverse plane
    'Ny': 50,
    'g': 1.,  # strong coupling constant
    'maxTime': 0.4,
    'inverseQsForMaxTime': 0,
    # posterior parameter sets (CSV table with the input keys of its columns
    # in a header), which replace the values below every event, e.g.
    # tables/posterior_jpsi_2507.14087_Kfactor.csv (the J/psi fit of
    # arXiv:2507.14087; needs nucleonModel hotspots, smearQs 1 and
    # useJIMWLK 1); tables/posterior5020_Nq3.csv is that of the configs of
    # arXiv:2409.19064 and later, not for new calculations; none: no
    # posterior
    'posteriorFile': "none",
    'posteriorSet': -1,  # set of the posterior file, counted from 0; -1: a
    # random set every event, 0: the MAP set (row 0 of the tables of
    # IP-Glasma)
    'seed': -1,  # set by generate_jobs.py -seed; -1 draws a random seed
    'useSeedList': 0,
    'projectile': "Au",
    'target': "Au",
    'sigmaNN': 42.,
    'useNucleus': 1,
    'readInitialWilsonLines': 0,
    'bMin': 0.,
    'bMax': 20.,
    'sampleBFromLinearDistribution': 1,
    'rotateReactionPlane': 0,
    'useSmoothNucleus': 0,
    'useFixedNpart': 0,
    'nucleiToAverage': 1,
    'gaussianWounding': 1,
    'nucleonPositionsFromFile': 0,
    'polarizationProjectile':
        0,  # 0: unpolarized; 1: longitudinal polarized; 2: transverse polarized
    'polarizationTarget':
        0,  # 0: unpolarized; 1: longitudinal polarized; 2: transverse polarized
    'polarizationProjectileJz': 0.,
    'polarizationTargetJz': 0.,
    'lightNucleusOption': 1,
    'useInputWSParams': 0,
    'radiusWS': 6.6,
    'diffusenessWS': 0.52,
    'beta2': 0.0,
    'beta3': 0.0,
    'beta4': 0.0,
    'gamma': 0.0,
    'deltaRnp': 0.,
    'deltaAnp': 0.,
    'forceDMin': 1,  # flag to force dMin for deformed nuclei
    'dMin': 0.9,  # fm
    'nucleonModel': "gaussian",  # gaussian, hotspots or strings
    'm': 0.2,  # infrared cut-off mass (GeV)
    'BG': 4.,
    'protonAnisotropy': 0.,
    'BGq': 0.3,
    'BGqVar': 0.0,
    'dqMin': 0.0,
    'omega': 1.0,
    'Nq': 3.,  # number of hot spots (nucleonModel hotspots)
    'NqFluc': 0.0,
    'shiftConstituentQuarkProtonOrigin': 1,
    # nucleonModel strings: density (k + 1) t^k of the hot spots along
    # their strings, from the junction (t = 0) to the ends (t = 1), k > -1;
    # 0: uniform, > 0: towards the ends, < 0: towards the junction
    'stringHotSpotPower': 0.,
    'QsMuRatio': 0.8,
    'smearQs': 1,
    'smearingWidth': 0.6,
    'UVDamp': 0.,
    'minimumQs2ST': 0.,
    'nucleusQsTableFileName': "qs2Adj_vs_Tp_vs_Y_240.in",
    'rapidity': 0.,  # rapidity of the gluon and hadron spectra
    'usePseudoRapidity': 0,
    'jacobianMass': 0.35,
    'useFluctuatingX': 1,
    'sqrtS': 200.,
    'projectileX': 0.01,  # Bjorken x of the projectile (useFluctuatingX 0;
    'targetX': 0.01,      # the final x with JIMWLK)
    'xQsFactor': 1.,
    'runningCoupling': 0,
    'mu0': 0.3,
    'c': 0.2,
    'runWithQs': 2,
    'runningCouplingQsFactor': 0.5,
    'runWithLocalQs': 0,
    'runWithKt': 0,
    'computeGluonMultiplicity': 0,
    'computeEccentricities': 0,
    'writeHydro': 1,  # epsilon-u-Hydro file for MUSIC
    'writeJazma': 0,
    'writeTmunu': 0,  # Tmunu file for KoMPoST
    'writeTmunuBinary': 0,  # KoMPoST reads the text file
    'writeOutputsToHDF5': 0,
    'LOutput': 30.,
    'sizeOutput': 512,
    'writeWilsonLines': 0,
    'useJIMWLK': 0,
    'jimwlkMu0': 0.28,
    'jimwlkLambdaQCD': 0.040,
    'jimwlkMass': 0.4,
    'jimwlkAlphaS': 0.,  # 0: running coupling
    'jimwlkRunningCoupling': 1,  # with jimwlkAlphaS 0: 1 square root, 2 noise
    'jimwlkDs': 0.005,
    'jimwlkInitialX': 0.01,
    'jimwlkSaveSnapshots': 0,
    'jimwlkXSnapshotList': [5e-3, 2e-3, 0.0001, 0.00005, 0.00001]
}

# 3DMCGlauber model
mcglauber_dict = {
    'database_name': "self",  # self: generate initial condition on the fly
    'Projectile': "Pb",  # projectile nucleus name
    'Target': "Pb",  # target nucleus name
    'nucleon_configuration_from_file': 0,
    'light_nucleus_option':
        0,  # light nucleus configurations from different nuclear structure theory
    'ProjPolarizationFlag':
        0,  # 0: unpolarized; 1: longitudinal polarized; 2: transverse polarized
    'TargPolarizationFlag':
        0,  # 0: unpolarized; 1: longitudinal polarized; 2: transverse polarized
    'Proj_polJz': 0,  # polarized Jz for projectile
    'Targ_polJz': 0,  # polarized Jz for target
    'resetProjWS': 0,  # 1: reset W_S for projectile
    'resetTargWS': 0,  # 1: reset W_S for projectile
    'roots': 17.3,  # collision energy (GeV)
    'useQuarks': 1,  # switch to use valence quarks
    'Q2': 1.,  # the scale when evaluating the pdf
    'b_min': 0.,  # minimum impact parameter (fm)
    'b_max': 20.,  # maximum impact parameter (fm)
    'NpartMin': 1,  # minimum number of participants
    'NpartMax': 1000,  # maximum number of participants
    'randomRPflag': 0,  # 1: randomize reaction plane rangle
    'cenMin': 0,  # centrality cut lower bound (%)
    'cenMax': 100,  # centrality cut upper bound (%)
    'seed': -1,  # random seed (-1: system)
    'N_sea_partons': 1,  # the number of soft gluon hot spots
    'only_event_statistics': 0,  # flag to only output the event_summary file
    'batch_density_output': 0,  # flag to generate density profiles in a batch
    'outputInitialEst': 1,  # flag to output initial state var vs. eta_s
    'cache_tables': 1,  # 1: use pre-generated tables for valence quark x
    # 0: re-generate tables for valence quark x
    'ISBaryonInStringJunction':
        0,  # 1: initial state baryon in the string junction
    # 0: initial state baryon in valence quark hotspots
    'FSBaryonFluctStringBreaking': 0,  # 0: baryon charge follow initial state
    # 1: baryon charge fluctuates in the string breaking
    'lambdaB':
        1.0,  # parameter the controls the strength of the baryon string breaking
    'lambdaBs': 1.0,  # Fraction of single-to-double string stopping
    # the relative probility to put a baryon charge in the string
    # rather than at the wounded nucleon remnant
    'FSbaryonInStringProb': 0.2,
    'FSElectricQFluctStringBreaking':
        0,  # 0: electric charge follow initial state
    # 1: electric charge fluctuates in the string breaking
    'lambdaQ':
        1.0,  # parameter the controls the strength of the electric Q fluctuation at string breaking
    'lambdaQs': 1.0,  # Fraction of single-to-double string stopping
    # the relative probility to put an electric charge in the string
    # rather than at the wounded nucleon remnant
    'FSelectricChargeInStringProb': 0.2,
    # rest mass per unit baryon charge (GeV) in the 3D-Glauber energy
    # profiles and estimators (0: off); a baryon charge takes up to
    # |B| m cosh(y_B) from its own string row. Set it equal to MUSIC's
    # string_baryon_rest_mass to keep the estimators consistent with hydro
    'baryon_rest_mass': 0.,
    # rest mass per unit electric charge (GeV) in the energy profiles and
    # estimators (0: off; m_pi = 0.1396 is the physical minimum); taken after
    # the baryons from what is left of the row. Match MUSIC's
    # string_charge_rest_mass
    'electric_charge_rest_mass': 0.,
    'BG': 4.,  # Gaussian width for sampling the valence quark positions
    'shadowing_factor':
        1.0,  # a shadowning factor for producing strings from multiple scatterings
    'fluct_Nstrings_per_NN_collision':
        1,  # fluctuate number of strings produced per NN collision
    'QCD_string_production_mode': 1,  # string production mode
    # 1: strings are produced randomly in the binary collision list
    # 2: strings are produced at the last binary collision
    'rapidity_loss_method': 2,  # 1: LEXUS
    # 2: parameterization
    # 3: parameterization with logit-normal fluctuation
    # 4: piece-wise param. with logit-normal fluct.
    'remnant_energy_loss_fraction':
        0.5,  # nucleon remnants energy loss fraction (fraction of string's y_loss) [0, 1]
    'yloss_param_slope':
        1.50,  # the slope parameter for yloss parameterization [0., 1.]
    'yloss_param_alpha1':
        2.50,  # the small y ~ y^alpha1 for yloss parameterization (>=1.)
    'yloss_param_alpha2':
        0.25,  # the large y ~ y^alpha2 for yloss parameterization [0., 1.]
    'yloss_param_fluct_var_RHIC':
        0.60,  # the variance of the logit-normal parameterized y_loss fluctuation
    'yloss_param_fluct_var_LHC':
        0.6,  # the variance of the logit-normal parameterized y_loss fluctuation
    'ylossParam4At2': 1.60,  # rapidity_loss_method == 4: yloss at y_init = 2
    'ylossParam4At4': 2.15,  # rapidity_loss_method == 4: yloss at y_init = 4
    'ylossParam4At6': 2.45,  # rapidity_loss_method == 4: yloss at y_init = 6
    'ylossParam4At8': 2.70,  # rapidity_loss_method == 4: yloss at y_init = 6
    'ylossParam4At10': 2.95,  # rapidity_loss_method == 4: yloss at y_init = 10
    'ylossParam4var':
        0.6,  # rapidity_loss_method == 4: variance of yloss fluct.
    'evolve_QCD_string_mode': 4,  # string evolution mode
    # 1: deceleration with fixed rapidity loss (m/sigma = 1 fm, dtau = 0.5 fm)
    # 2: deceleration with LEXUS sampled rapidit loss (both dtau and sigma fluctuate)
    # 3: deceleration with LEXUS sampled rapidit loss (m/sigma = 1 fm, dtau fluctuates)
    # 4: deceleration with LEXUS sampled rapidit loss (dtau = 0.5 fm, m/sigma fluctuates)
    'tau_form_mean': 0.5,
    'tau_form_fluct_gamma_beta': 1.0,
    # event-averaged string source for MUSIC's Initial_profile 132. MUSIC's
    # Initial_profile 132 switches it on (event_averaged_source = 1), and
    # the string source settings of 3dMCGlauber (string_source_sigma_x,
    # string_source_sigma_eta, stringTransverseShiftFrac, string_tilt_update,
    # stringPreEqFlowFactor, baryon_rest_mass, electric_charge_rest_mass)
    # are then set from MUSIC's (see configure_event_averaged_source)
    'event_averaged_source': 0,  # 1: write the event-averaged source
    'averaged_source_nev': 1000,  # number of events averaged into a source
    'averaged_source_file': "event_averaged_source.dat",  # float32 table
    # grid of the source, which MUSIC uses as its hydro grid; centred at 0,
    # size = distance between the first and last cell centres
    'averaged_source_eta_size': 16.,  # eta_s size
    'averaged_source_neta': 161,  # number of points in eta_s
    'averaged_source_x_size': 30.,  # x size (fm)
    'averaged_source_nx': 151,  # number of points in x
    'averaged_source_y_size': 30.,  # y size (fm)
    'averaged_source_ny': 151,  # number of points in y
    'averaged_source_align': 1,  # 1: shift each event to the centroid of
    # its mid-rapidity strings and rotate its Psi_2 onto +x; 0: no alignment
    'averaged_source_eta_window': 0.5,  # |eta_s| window of those strings
}

# KoMPoST
kompost_dict = {
    'KoMPoSTInputs': {
        'tIn': 0.1,
        'tOut': 0.8,
        'InputFile': "Tmunu.dat",
        'OutputFileTag': "ekt_tIn01_tOut08",
    },
    'KoMPoSTParameters': {
        'EtaOverS': 0.12,  # specific shear viscosity
        'EtaOverSTemperatureScale': 0.1,
        'EVOLUTION_MODE':
            1,  # 0 for free-streaming, 1: for "KoMPoST" EKT evolution
        'ENERGY_PERTURBATIONS': 1,
        'MOMENTUM_PERTURBATIONS': 1,
        'DECOMPOSITION_METHOD': 1,
    },
    'EventInput': {
        'normFactor':
            0.287,  # Tmunu is normalized by this factor after being read in
        'afm': 0.0664062,  # lattice spacing in fm
        'Ns': 512,  # number of grid points on a square lattice
        'xSTART': 0,  # The first grid point to include in the x direction
        'xEND': 511,  # The last grid point to include in the x direction
        'ySTART': 0,  # The first grid point to include in the y direction
        'yEND': 511,  # The last grid point to include in the y direction
    },
}

# MUSIC: every input parameter of the pinned MUSIC (11f1d44). The entries
# not tuned for iEBE-MUSIC have MUSIC's own default values, so listing them
# does not change a run. Inputs whose MUSIC default follows from another input
# are left as comments: setting them here would fix that default.
music_dict = {
    'echo_level': 1,  # control the mount of message output to screen
    'beastMode': 0,  # adaptive grid and accelerated evolution (0: off)
    'beastModeCoarsenTolerance': 0.01,  # tolerance for coarsening the grid
    'beastModeMaxCoarsenFactor': 4,  # maximum coarsening factor of the grid
    'vacuumSkipEnergy': -1,  # GeV/fm^3: skip the flux and viscous update
    # where the stencil is below it (0: off; negative: the beastMode default)
    'mode': 2,  # MUSIC running mode 2: Evolution only.
    'Initial_profile': 9,  # type of initial condition 
    # 9: IPGlasma (full Tmunu),
    #   -- 91: e and u^\mu,
    #   -- 92: e only,
    #   -- 93: e, u^\mu, and pi^\munu
    # 11: 3dMCGlauber initial condition at a constant tau surface
    #     based on the nuclear thickness funciton TA and TB
    #   -- 111: 3dMCGlauber smooth initial condition (arXiv:2003.05852)
    #   -- 112: generalization of arXiv:2003.05852 with yLfrac (arXiv:2106.08125)
    #   -- 113: event-by-event TA TB version of 112 (arXiv:2203.15718)
    # 13: dynamical initialization (3dMCGlauber_dynamical)
    #   -- 131: 3dMCGlauber with zero nucleus thickness
    #   -- 132: event-averaged string source of 3dMCGlauber, deposited at
    #           Initial_time_tau_0 on the grid of its file (the grid
    #           settings below are not used); 3dMCGlauber averages
    #           averaged_source_nev events of the centrality class
    'dynamicGridDetermination': 1,  # size the grid from the strings (13, 131)
    'output_initial_density_profiles': 0,  # output the initial 3D densities
    'initialize_with_entropy': 0,  # 0: initialize with energy density
    # 1: initialize with entropy density

    # parameters for the eta profiles in entropy density and net baryon density
    # Initial_profile == 11, 111, 112, 113
    'Initial_participantList_Filename': 'initial/participants_event.dat',
    'Initial_TA_Distribution_Filename': 'initial/initial_TA.dat',
    'Initial_TB_Distribution_Filename': 'initial/initial_TB.dat',
    'nucleon_width': 0.5,  # nucleon width for the participant profiles (fm)
    'ecm': 200.,  # collision energy
    'Eta_plateau_size':
        5.4,  # [-Eta_plateau_size/2, Eta_plateau_size/2] for entropy density
    'Eta_fall_off': 0.3,  # Gaussian width fall off for entropy density
    'eta_m': 5.0,  # parameter for tilded longitudinal profile
    'yL_frac': 0.0,  # shifted source model only yL = yL_frac*y_CM
    'tilted_fraction':
        0.,  # fraction of tilted vs. shifted longitudinal profiles
    'initial_eta_rhob_profile': 1,  # eta_s profile of the net baryon density
    # 1: Gaussian, 2: Gaussians with a central plateau
    'eta_rhob_0': 1.5,  # peak position of the net baryon density
    'eta_rhob_width': 1.0,  # Gaussian width (initial_eta_rhob_profile 1)
    'eta_rhob_plateau_height': 0.5,  # relative central plateau height (2)
    'eta_rhob_width_1': 0.2,  # Gaussian width for |eta| > |eta_0|
    'eta_rhob_width_2': 1.0,  # Gaussian width for |eta| < |eta_0|
    'eta_rhob_asym': 1.0,  # asymmetry of the net baryon density profile
    'omega_rhob': 0.,  # participant fraction in the net baryon density

    # parameters for Initial_profile == 13 or 131
    'string_source_sigma_x': 0.5,  # the transverse size of the hotspot [fm]
    'string_source_sigma_eta': 0.5,  # the smearning size of the hotspot in eta
    'stringTransverseShiftFrac':
        0.0,  # control the shift of transverse coord as a function of eta for string
    'stringPreEqFlowFactor': 0.0,  # pre-Eq. flow factor
    'string_dump_mode': 1,  # how the string energy is deposited
    'string_source_tau_max': 10.,  # string sources later than this (fm/c)
    # are deposited at this time
    'string_baryon_rest_mass': 0.,  # rest mass per unit baryon charge (GeV)
    # of a string (0: off): the baryon is put on its string and takes up to
    # |B| m cosh(y_B) of its own string row's energy
    'string_charge_rest_mass': 0.,  # rest mass per unit electric charge
    # (GeV) of a string (0: off; m_pi = 0.1396 is the physical minimum): the
    # charge is put on its string and takes up to |Q| m cosh(y_Q) of what is
    # left of its row after the baryons (no effect with
    # use_rhoQS_to_rhoB_ratios = 1)
    'string_tilt_update': 0,  # flag to update the tilt of the strings
    'string_quench_factor': 0.,  # energy loss factor of the strings
    'parton_quench_factor': 1.,  # energy loss factor of the partons

    # read in initial conditions from external file (Initial_profile == 9x)
    'Initial_Distribution_input_filename': 'initial/epsilon-u-Hydro.dat',
    's_factor': 1.000,  # normalization factor read in initial data file
    'preEqVisFactor': 1.0,  # additional scale factor for initial viscous tensor
    # initial condition file for AMPT (Initial_profile == 30)
    'Initial_Distribution_AMPT_filename': 'initial/initial_AMPT.dat',
    'Initial_time_tau_0':
        0.4,  # starting time of the hydrodynamic evolution (fm/c)
    'Delta_Tau': 0.005,  # time step to use in the evolution [fm/c]
    'dtaudxRatio': 0.1,  # maximum Delta_Tau/Delta_x (CFL condition)
    'reset_dtau_use_CFL_condition': 1,  # reduce Delta_Tau to the CFL limit
    'Total_evolution_time_tau':
        30.,  # the maximum allowed running evolution time (fm/c)
    'boost_invariant': 1,  # whether the simulation is boost-invariant 
    'Eta_grid_size': 14.0,  # spatial rapidity range
    # [-Eta_grid_size/2, Eta_grid_size/2 - delta_eta]
    # 'Eta_grid_min', 'Eta_grid_max': an asymmetric eta_s range, which
    # replaces Eta_grid_size (MUSIC default: -/+ Eta_grid_size/2)
    'Grid_size_in_eta':
        1,  # number of the grid points in spatial rapidity direction
    'X_grid_size_in_fm':
        20.0,  # spatial range along x direction in the transverse plane
    # [-X_grid_size_in_fm/2, X_grid_size_in_fm/2]
    'Y_grid_size_in_fm':
        20.0,  # spatial range along x direction in the transverse plane
    # [-X_grid_size_in_fm/2, X_grid_size_in_fm/2]
    'Grid_size_in_x': 200,  # number of the grid points in x direction
    'Grid_size_in_y': 200,  # number of the grid points in y direction
    'gridPadding': 3,  # grid padding size in the transverse plane (fm)
    'Runge_Kutta_order': 2,  # order of the Runge-Kutta time step (1 or 2)
    'Minmod_Theta': 1.8,  # theta parameter in the min-mod like limiter
    # 'face_reconstruction': what the KT face fluxes limit
    # (0: tau T^{tau mu}, 1: e, n, u^mu; MUSIC default: 1 with beastMode > 0)
    'gpu_backend': 0,  # 0: CPU, 1: device kernels on CPU, 2: Metal, 3: CUDA
    'gpu_float': 0,  # 1: run the device kernels in float
    'gpu_store_q': -1,  # 1: carry tau T^{tau mu} on the device
    # (-1: the default of gpu_float)
    'EOS_to_use': 9,  # type of the equation of state
    # 0: ideal gas
    # 1: EOS-Q from azhydro
    # 7: lattice EOS s95p-v1.2 for UrQMD
    # 9: hotQCD EOS with UrQMD
    # 91: hotQCD EOS with SMASH
    # 14: neos_BQS lattice EoS at finite mu_B
    # 17: BEST lattice EoS at finite mu_B
    'Include_QS_Yes_1_No_0': 0,  # propagate electric charge and strangeness
    'use_rhoQS_to_rhoB_ratios': 0,  # fix n_Q and n_S as ratios of n_B
    # (alias: use_BQ_ratios)
    'ratio_q': 0.4,  # n_Q/n_B for use_rhoQS_to_rhoB_ratios
    'ratio_s': 0.,  # n_S/n_B for use_rhoQS_to_rhoB_ratios
    # transport coefficients
    'quest_revert_strength': 1.0,  # the strength of the viscous regulation
    'Du_from_ideal_EoM': 1,  # partial_tau u^i in dilute cells from the ideal
    # equations of motion (1) or from a backward time difference (0)
    'Du_from_ideal_EoM_e_dilute': 0.003,  # dilute cells for Du_from_ideal_EoM
    'FlagResumTransportCoeff': 0,  # switch to use resummed transport coeff.
    'FlagResetCausality': 0,
    'resumTransCoeffAlpha': 1.5,  # resummed transport coeff. control parameter
    'turn_on_bulk_chem':
        0,  # flag to include chemical equilibration as an effective bulk viscosity
    'chem_rate_C': 1,  # coefficient for chemical equilibration rate R = CT
    'Viscosity_Flag_Yes_1_No_0': 1,  # turn on viscosity in the evolution
    'Include_Shear_Visc_Yes_1_No_0': 1,  # include shear viscous effect
    'Shear_to_S_ratio': 0.12,  # value of \eta/s
    'shear_relax_time_factor': 5.,  # tau_pi = factor*eta/(e + P)
    'T_dependent_Shear_to_S_ratio': 0,  # flag to use temperature dep. \eta/s(T)
    # T_dependent_Shear_to_S_ratio == 2:
    # eta/s = min + slope*(T - Tc)*(T/Tc)^curv, Tc = 0.154 GeV
    'shear_viscosity_2_min': 0.08,
    'shear_viscosity_2_slope': 1.,
    'shear_viscosity_2_curv': 0.,
    # T_dependent_Shear_to_S_ratio == 3: piecewise linear with a kink
    'shear_viscosity_3_eta_over_s_T_kink_in_GeV': 0.16,
    'shear_viscosity_3_eta_over_s_low_T_slope_in_GeV': 0.,
    'shear_viscosity_3_eta_over_s_high_T_slope_in_GeV': 0.,
    'shear_viscosity_3_eta_over_s_at_kink': 0.08,
    'muB_dependent_Shear_to_S_ratio':
        1,  # flag to use temperature dep. \eta/s(T, muB)
    'shear_muBf0p2':
        1.,  # piece-wise eta/s(muB) for muB_dependent_Shear_to_S_ratio == 7
    'shear_muBf0p4':
        1.,  # piece-wise eta/s(muB) for muB_dependent_Shear_to_S_ratio == 7
    'shear_muBDep_alpha': 1.,  # parameters of the eta/s(muB) dependence
    'shear_muBDep_slope': 1.,
    'shear_muBDep_scale': 0.6,
    'Include_Bulk_Visc_Yes_1_No_0': 1,  # include bulk viscous effect
    'T_dependent_zeta_over_s': 7,  # parameterization of \zeta/s(T)
    # (alias: T_dependent_Bulk_to_S_ratio)
    'Bulk_relaxation_time_type': 0,  # parameterization of tau_Pi
    'bulk_relax_time_factor': 1./14.55,  # tau_Pi factor
    # T_dependent_zeta_over_s == 2
    'bulk_viscosity_2_normalisation': 0.33,
    'bulk_viscosity_2_width_in_GeV': 0.08,
    'bulk_viscosity_2_peak_in_GeV': 0.18,
    # T_dependent_zeta_over_s == 3
    'bulk_viscosity_3_zeta_over_s_max': 0.1,
    'bulk_viscosity_3_zeta_over_s_width_in_GeV': 0.05,
    'bulk_viscosity_3_zeta_over_s_T_peak_in_GeV': 0.18,
    'bulk_viscosity_3_zeta_over_s_lambda_asymm': 0.,
    # T_dependent_zeta_over_s == 10
    'bulk_viscosity_10_max': 0.,
    # 'bulk_viscosity_10_max_muB0p4' (MUSIC default: bulk_viscosity_10_max)
    # 'bulk_viscosity_10_max_muB0p2' (MUSIC default: the mean of
    #     bulk_viscosity_10_max and bulk_viscosity_10_max_muB0p4)
    'bulk_viscosity_10_width_high': 0.1,
    'bulk_viscosity_10_width_low': 0.015,
    'bulk_viscosity_10_T_peak': 0.17,
    'bulk_viscosity_10_T_peak_muBcurv': 0.,
    'Include_second_order_terms':
        1,  # include second order non-linear coupling terms
    'Include_vorticity_terms': 0,  # include vorticity coupling terms
    'Include_Rhob_Yes_1_No_0': 0,
    'turn_on_baryon_diffusion': 0,
    'kappa_coefficient': 0.4,
    'store_hydro_info_in_memory': 0,  # keep the evolution in memory

    # thermal photons and dileptons computed in memory during the evolution
    # (needs MUSIC built with photon_emission; compute_photon_emission in
    # control_dict switches it on). The photon_dict below sets the rate tables
    # and the temperature cuts; the EM_ settings take precedence over their
    # counterparts there.
    'turn_on_EM_emission': 0,  # set by compute_photon_emission
    # the photon_dict parameter file, relative to the MUSIC folder (MUSIC's
    # default name; called parameters.dat before MUSIC 39fd871); not a *.dat
    # file in that folder, which sweeper.sh moves after every event
    'emission_parameter_file': 'photonParameters.input',
    # with beastMode 2 and 3, MUSIC halves the time stride with each dtau
    # doubling and the x and y strides with each grid coarsening (minimum 1),
    # so that an emission frame keeps its time and transverse extent
    'emission_every_N_timesteps': 1,  # hydro steps per emission slice
    'emission_every_N_x': 1,  # hydro cells per emission sample in x
    'emission_every_N_y': 1,  # hydro cells per emission sample in y
    'emission_every_N_eta': 1,  # hydro cells per emission sample in eta_s
    # only cells with e > emission_emin (GeV/fm^3) emit; a positive value
    # keeps the hydro running after freeze-out until every cell is below it
    'emission_emin': 0.,
    'EM_Rate_T_sw': 0.180,  # QGP to hadron gas switching temperature (GeV)
    'EM_Rate_T_sw_high': 0.,  # upper end of a linear switching window (GeV)
    # (0: a sharp switch at EM_Rate_T_sw)
    'EM_include_viscosity': 1,  # include viscous corrections to the rates
    'EM_turn_on_muB': 1,  # include the baryon chemical potential in the rates
    'EM_photon_q_i': 0.2,  # minimum p_T of photons and dileptons (GeV)
    'EM_photon_q_f': 4.0,  # maximum p_T of photons and dileptons (GeV)
    'EM_photon_y_i': 0.,  # minimum photon rapidity
    'EM_photon_y_f': 0.,  # maximum photon rapidity
    # a cell emits only at momentum rapidities within EM_delta_y_max of its
    # longitudinal flow rapidity (<= 0: no cut)
    'EM_delta_y_max': 3.,
    'EM_dilepton_mass_i': 1.0,  # minimum dilepton invariant mass (GeV)
    'EM_dilepton_mass_f': 3.0,  # maximum dilepton invariant mass (GeV)
    'EM_dilepton_y_i': 0.,  # minimum dilepton rapidity
    'EM_dilepton_y_f': 1.,  # maximum dilepton rapidity
    'EM_dileptonType': 0,  # 0: electrons, 1: muons
    'EM_np': 12,  # number of p_T points (Gauss-Legendre in ln p_T)
    'EM_nphi': 24,  # number of azimuthal angle points (>= 2*EM_vnOrder - 1)
    'EM_nrapidity': 1,  # number of photon rapidity points
    'EM_nMInv': 11,  # number of dilepton invariant mass points
    'EM_vnOrder': 5,  # number of Fourier orders, including order zero
    # (5: up to v_4; called EM_norder before MUSIC 355d0b1)
    'EMRate_alphaS': 0.2,  # alpha_s of the QGP photon and dilepton rates
    'EM_turn_on_dilepton': 1,  # compute the QGP dilepton emission
    'EM_dilepton_rate_order': 1,  # QGP dilepton rate: 0: LO, 1: NLO

    # switches to output evolution information
    'output_hydro_debug_info': 0,  # flag to output debug information
    'output_evolution_data': 0,  # flag to output evolution history to file
    'output_movie_flag': 0,
    'output_evolution_T_cut': 0.145,
    'output_evolution_e_cut': 0.15,
    'output_evolution_ideal_only': 0,  # only ideal part of the evolution
    'outputBinaryEvolution': 1,  # output evolution file in binary format
    'output_hydro_params_header': 0,  # header for output_evolution_data == 1
    'output_outofequilibriumsize': 0,  # output inverse Reynolds numbers
    'output_vorticity': 0,  # output the vorticity (set by
    # compute_polarization)
    'output_OAM_density_Evolution': 0,  # output the orbital angular momentum
    'output_evolution_every_N_eta': 1,  # output evolution file every Neta steps
    'output_evolution_every_N_x': 1,  # output evolution file every Nx steps
    # (MUSIC uses the same step in y)
    'output_evolution_every_N_timesteps':
        10,  # output evolution every Ntime steps

    # parameters for freeze out and Cooper-Frye
    'Do_FreezeOut_Yes_1_No_0': 1,  # flag to find freeze-out surface
    'Do_FreezeOut_lowtemp': 1,  # flag to include cold corona
    'freeze_out_tau_start_max':
        2,  # the maximum freeze-out starting time [fm/c]
    'freeze_out_method': 4,  # method for hyper-surface finder
    # 4: Cornelius
    'freeze_surface_in_binary':
        1,  # switch to output surface file in binary format
    'average_surface_over_this_many_time_steps':
        10,  # the step skipped in the tau
    'freeze_Ncell_x_step': 1,
    'freeze_Ncell_eta_step': 1,
    'use_eps_for_freeze_out': 1,  # find freeze-out surface 
    # 0: use temperature, 1: use energy density
    'T_freeze': 0.12,  # freeze-out temperature for use_eps_for_freeze_out 0
    # 'epsilon_freeze': an alias of eps_switch, which takes precedence
    'N_freeze_out': 1,
    'eps_switch': 0.18,
    'eps_freeze_max': 0.18,
    'eps_freeze_min': 0.18,
    'epsFO_low': 0.05,
    'freeze_eps_flag': 0,  #0: use eps_freeze_max and eps_freeze_min
    #1: read eps_freeze from an external file
    'freeze_list_filename': 'eps_freeze_list_s95p_v1.dat',  # freeze_eps_flag 1

    # thermal spectra and observables (MUSIC modes 1, 3, 4, 13, 14)
    'particle_spectrum_to_compute': 0,  # 0: all; otherwise this particle ID
    'number_of_particles_to_include': 2,  # number of thermal particles
    'max_pseudorapidity': 5.,  # spectra in (0, max_pseudorapidity)
    'pseudo_steps': 51,  # number of (pseudo)rapidity points
    'phi_steps': 48,  # number of azimuthal angle points
    'min_pt': 0.,  # minimum p_T (GeV)
    'max_pt': 3.,  # maximum p_T (GeV)
    'pt_steps': 30,  # number of p_T points
    'pseudofreeze': 1,  # spectra in equally spaced pseudorapidity
    'Include_deltaf': 1,  # include the shear viscous delta f
    'Include_deltaf_bulk': 0,  # include the bulk viscous delta f
    'Include_deltaf_qmu': 0,  # include the baryon diffusion delta f
    'deltaf_14moments': 0,  # delta f from the 14-moment approximation
    'dNdy_y_min': -0.5,  # rapidity range of dN/dy
    'dNdy_y_max': 0.5,
    'dNdy_eta_min': -2.,  # pseudorapidity range of dN/deta
    'dNdy_eta_max': 2.,
    'dNdy_nrap': 30,  # number of (pseudo)rapidity bins
    'dNdyptdpt_y_min': -0.5,  # rapidity range of the p_T spectra
    'dNdyptdpt_y_max': 0.5,
    'dNdyptdpt_eta_min': -0.5,  # pseudorapidity range of the p_T spectra
    'dNdyptdpt_eta_max': 0.5,
}

# photon_emission: the parameter file of photonEmission_hydroInterface,
# which MUSIC reads for its in-memory emission (emission_parameter_file).
# MUSIC samples its own grid and sets hydro_flag, tau_start, tau_end,
# turn_off_transverse_flow (0) and enable_polyakov_suppression (0). Its
# music_dict EM_ settings replace np, nphi, nrapidity, nMInv, norder,
# alpha_s, turn_on_dilepton, dilepton_rate_order, photon_q_i/f,
# photon_y_i/f, delta_y_max, dilepton_mass_i/f, dilepton_y_i/f, dileptonType,
# turn_on_muB, HydroinfoVisflag and T_sw_low/high. A value that a user file
# or a parameter file sets for one of these here is passed on to the EM_
# setting, unless music_dict of the user file sets that EM_ setting itself.
photon_dict = {
    'hydro_flag': 2,  # read in mode for hydro medium
    # 0: read in hdf5 file
    # 1: read in binary file output from MUSIC
    # 2: read in binary file output from new MUSIC (no grid)
    # 3: read in binary file output from new MUSIC (on grid)
    'hydro_nskip_tau': 1,  # read in hydro slice every hydro_nskip_tau
    # steps from the medium file
    # (only works for hydro_flag = 1)
    'Xmin': -15.0,  # minimum points along x direction
    'dx': 0.1,  # lattice spacing along x direction
    'Ymin': -15.0,  # minimum points along y direction
    'dy': 0.1,  # lattice spacing along y direction
    'tau_start': 0.4,  # emission start time (fm)
    'tau_end': 30.0,  # emission end time (fm)
    'dTau': 0.1,  # lattice spacing along tau direction
    'neta': 10,  # number of points in eta direction
    'eta_i': 0.0,  # beginning value of eta slice
    'eta_f': 3.0,  # end value of eta slice
    'np': 12,  # number of Gauss-Legendre points in ln(q) for photon momentum
    'nphi': 24,  # number of uniform azimuthal points (>= 2*norder - 1)
    'nrapidity': 1,  # number of points for photon rapidity
    'photon_q_i': 0.2,  # the smallest photon momentum to be calculated
    'photon_q_f': 4.0,  # the largest photon momentum to be calculated
    'photon_phi_q_i': 0.0,  # the smallest angle of photon momentum
    'photon_phi_q_f': 6.2831853,  # the largest angle of photon momentum
    'photon_y_i': 0.0,  # the smallest photon rapidity
    'photon_y_f': 0.0,  # the largest photon rapidity
    'delta_y_max': 3.,  # skip cell emission at |y - Y_cell| > delta_y_max,
    # with Y_cell the cell's longitudinal flow rapidity (<= 0: no cut)
    'nMInv': 11,  # number of points for dilepton invariant mass
    'dilepton_mass_i': 1.0,  # the smallest dilepton mass (GeV)
    'dilepton_mass_f': 3.0,  # the largest dilepton mass (GeV)
    'dilepton_y_i': -0.5,  # the dilepton rapidity integration limit
    'dilepton_y_f': 0.5,  # the dilepton rapidity integration limit
    'dileptonType': 0,  # 0: electrons, 1: muons
    'turn_on_dilepton': 1,  # 1: compute QGP dilepton emission, 0: skip it
    'dilepton_rate_order': 1,  # QGP dilepton rate: 0: LO, 1: NLO
    'alpha_s': 0.2,  # alpha_s of the QGP photon and dilepton rates
    'norder': 5,  # Fourier orders n = 0..norder-1 (5: up to v4)
    'turn_on_muB': 1,  # flag to include muB dependence in photon rates
    'T_dec': 0.105,  # freeze out temperature (GeV)
    'T_sw_high': 0.180,  # high end of the switching temperature
    'T_sw_low': 0.1795,  # low end of the switching temperature
    'T_cuthigh': 0.80,  # maximum allowed emission T (GeV)
    'T_cutlow': 0.10,  # minimum allowed emission T (GeV)
    'calHGIdFlag':
        0,  # Flag to decide whether to calculate individual HG channels
    'PhotonemRatetableInfo_Emin':
        0.05,  # minimum photon energy in the photon rate tables
    'PhotonemRatetableInfo_Tmin':
        0.10,  # minimum temperature in the photon rate tables
    'PhotonemRatetableInfo_dE':
        0.05,  # lattice space of energy in the photon rate tables
    'PhotonemRatetableInfo_dT':
        0.002,  # lattice space of temperature in the photon rate tables
    'HydroinfoVisflag':
        1,  # determine whether to read in the viscous evolution information
    'HydroinfoBuffersize':
        500,  # set the buffer size for hydro evolution profile
    'turn_off_transverse_flow':
        0,  # flag to turn off transverse flow in the photon calculation
    'enable_polyakov_suppression':
        0,  # apply the polyakov suppression to QGP photon rates
    'differential_flag':
        0,  # determine whether to output differential photon yield and vn
    # 1: differential in T and tau
    # 2: differential in x and tau
    # 10: differeitial in all options above
    'nTaucut':
        50,  # number of points in tau (range of tau is specified by tau_start and tau_end)
    'nTcut':
        50,  # number of points in T (range of T is specified by T_cuthigh and T_cutlow)
    'n_xperp_cut': 101,  # number of points in x
    'xperp_cuthigh': 10.0,  # maximum value in x (fm)
    'xperp_cutlow': -10.0,  # minimum value in x (fm)
}

# iSS
iss_dict = {
    'hydro_mode': 2,  # mode for reading in freeze out information
    'music_binary_surface_columns': 36,  # pinned MUSIC writes nQ and nS
    'afterburner_type': 1,  # 0: PDG_Decay, 1: UrQMD, 2: SMASH, 3: JAM
    'turn_on_bulk': 0,  # read in bulk viscous pressure
    'turn_on_rhob': 0,  # read in net baryon chemical potential
    'turn_on_diff': 0,  # read in baryon diffusion current
    'regulateEOS': 1,  # regulate T and mu with the afterburner's HRG EOS
    'include_deltaf_shear': 1,  # include delta f contribution from shear
    'include_deltaf_bulk': 1,  # include delta f contribution from bulk
    'include_deltaf_diffusion':
        0,  # include delta f contribution from diffusion
    'bulk_deltaf_kind':
        1,  # 0: 14-momentum approximation, 1: relaxation time approximation
    'restrict_deltaf': 0,  # flag to apply restriction on the size of delta f
    'deltaf_max_ratio': 1.0,  # the maximum allowed size of delta f w.r.t f0
    'quantum_statistics': 1,  # include quantum statistics (1: yes, 0: no)
    'calculate_polarization': 0,  # switch to compute Lambda's polarization
    'polarizationRapType': 1,  # 0: rapidity; 1: pseudorapidity; 2: both
    'randomSeed': -1,  # If <0, use system clock.
    'calculate_vn': 0,  # 1/0: whether to calculate the 
    'MC_sampling': 4,  # Monte-Carlo sampling mode
    # (not required for spectra calculation).
    # 0: No sampling.
    # 1: use dN_dxtdetady to sample on boost-invariant surfaces.
    # 2: use dN_dxtdy to sample.
    # 3: use dN_pTdpTdphidy to sample on boost-invariant surfaces
    #    (overwrites calculate_vn to be 1).
    # 4: fast sampler (FSSW).
    # 5: microcanonical Cooper-Frye sampler.
    # 6: FSSW looping over fluid cells first: in each cell, the number of
    #    hadrons is Poisson with the summed thermal yield as its mean, and
    #    the species are picked with their yields as weights.
    # 7: canonical ensemble (FSSW): the net baryon number, strangeness, and
    #    electric charge of the sampled hadrons are fixed integers in every
    #    event; the charges of any part of the surface fluctuate.
    # MC_sampling = 7: the net (B, S, Q) of each event default to the surface
    # means, rounded up with the probability of their fractional parts.
    # Set an integer to fix it instead (before decays; weak decays change S).
    # None: not written to iSS_parameters.dat (iSS checks only for the key).
    'canonical_net_baryon': None,
    'canonical_net_strangeness': None,
    'canonical_net_charge': None,
    'canonical_max_attempts': 1e8,  # give up after this many draws
    # Finite correlation length for MC_sampling = 7: with
    # canonical_patch_delta_xperp > 0, the surface is split into spatial
    # patches, and each patch is sampled canonically at an integer charge
    # target: its hydro mean plus Gaussian charge transfers with its
    # neighbors across shared faces. The event total stays fixed.
    'canonical_patch_delta_xperp': 0.,  # patch size in x and y (fm); 0: off
    'canonical_patch_delta_eta': 0.5,  # patch size in eta_s (3+1D only)
    # f: each patch's charge covariance is about f times its grand-canonical
    # one; 0 fixes every patch at its mean.
    'canonical_patch_exchange': 0.5,
    'microcanonical_patch_energy': 10.0,  # rest-frame energy per patch (GeV)
    'microcanonical_max_mass': 2.5,  # upper pole mass limit (GeV)
    # Minimum Markov steps per patch before sampling and between events.
    'microcanonical_warmup_steps': 1000000,
    'microcanonical_steps_between_events': 500,
    # Maximum spacetime rapidity bin width over eta_s_LB to eta_s_RB for 2+1D.
    'microcanonical_delta_eta': 0.4,
    'sample_upto_desired_particle_number':
        0,  # 1: flag to run sampling until desired
    # particle numbers is reached
    'number_of_repeated_sampling': 10,  # number of repeaded sampling
    'number_of_particles_needed': 100000,  # number of hadrons to sample
    'maximum_sampling_events': 10000,
    'sample_y_minus_eta_s_range': 4,  # y_minus_eta_s will be sampled
    'sample_pT_up_to': -1,  # Up to this value will pT be sampled; 
    # if<0 then use the largest value in the pT table.
    'dN_dy_sampling_model': 30,  # 30: Use Poisson distribution to sample the 
    #      whole dN_dy.
    'dN_dy_sampling_para1': 0.16,  # Additional parameters for dN/dy sampling. 
    # -- For dN_dy_sampling_model==10 or 20,
    'perform_decays': 0,  # flag to perform resonance decay
    'perform_checks': 0,  # flag to perform tests for the sampler
    'include_spectators': 0,  # flag to include spectators
    'local_charge_conservation': 0,  # flag to impose local charge conservation
    'global_momentum_conservation': 0,  # flag to impose GMC
    'y_LB': -5.0,  # lower bound for y-sampling; 
    'y_RB': 5.0,  # upper bound for y-sampling;
    'output_samples_into_files':
        0,  # output particle samples into individual files
    'store_samples_in_memory': 1,  # flag to store particle samples in memory
    'use_UrQMD_format': 0,  # write UrQMD file 14 from sampled particles
    'run_urqmd_in_memory': 1,  # run the UrQMD cascade linked into iSS
    'urqmd_duration': 8000,  # cascade duration in fm/c
    'urqmd_max_step': 8000,  # maximum cascade timestep in fm/c
    'urqmd_seed': -1,  # inherit the resolved iSS seed
    'run_smash_in_memory': 0,  # run the SMASH cascade linked into iSS
    'smash_end_time': 8000,  # absolute cascade end time in fm/c
    'smash_seed': -1,  # inherit the resolved iSS seed
    'run_jam_in_memory': 0,  # run the JAM2 cascade linked into iSS
    'jam_duration': 8000,  # cascade end time in fm/c, starting at t = 0
    'jam_max_step': 8000,  # maximum cascade step in fm/c
    'jam_seed': -1,  # inherit the iSS seed or override with 1 through 900000000
    'use_OSCAR_format': 0,  # output results in OSCAR format
    'use_OSCAR2013': 0,  # use OSCAR 2013 when OSCAR output is enabled
    'use_gzip_format': 0,  # output results in gzip format
    'use_binary_format': 1,
    'calculate_vn_to_order': 9,  # v_n's are calculated up to this order
    'use_pos_dN_only':
        0,  # 1: all negative emission functions will be skipped. 
    'grouping_particles': 1,  # 0/1: Particles will be re-order according to 
    # their mass. This parameter combined with
    # grouping_tolerance parameter can make particles
    # with similar mass and chemical potentials to be
    # sampled together.
    'grouping_tolerance': 0.01,  # If two particles adjacent in the table have 
    # mass and chemical potentials close within this
    # relative tolerance, they are considered to be
    # identical and will be sampled successively
    # without regenerating the dN / (dxt deta dy)
    # matrix for efficiency.
    'minimum_emission_function_val':
        1e-30,  # If dN/(dx_t deta dy) is evaluated to 
    # be smaller than this value, then it
    # is replaced by this value.
    'use_historic_flow_output_format': 0,
    'eta_s_LB': -0.5,  # lower bound for eta_s sampling; used only when 
    # sampling using total energy flux
    'eta_s_RB': 0.5,  # upper bound for eta_s sampling.
    'use_dynamic_maximum': 0,  # 0/1: Whether to automatically reduce the 
    # guessed maximum after some calculations.
    # Work only when MC_sampling is set to 2.
    'adjust_maximum_after': 100000,  # Used only when use_dynamic_maximum=1. 
    # After the number of sampling given by
    # this parameter the guessed maximum is
    # adjusted.
    'adjust_maximum_to': 1.2,  # [1,inf]: When guessed maximum is adjusted, 
    # it is adjusted to the "observed maximum"
    # multiplied by this value. Note that the
    # "observed maximum" is measured relative to
    # the guessed maximum. See code for details.
    'calculate_dN_dtau': 0,  # Output dN_dtau table. Only applicable 
    # if MC_sampling parameter is set to 1.
    'bin_tau0': 0.6,  # used to generate bins for 
    # calculate_dN_dtau_using_dN_dxtdeta function
    'bin_dtau': 0.2,  # used to generate bins for 
    # calculate_dN_dtau_using_dN_dxtdeta function
    'bin_tau_max': 17.0,  # used to generate bins for 
    # calculate_dN_dtau_using_dN_dxtdeta function
    'calculate_dN_dx': 0,  # Output dN_dx table. Only applicable 
    # if MC_sampling parameter is set to 1.
    'bin_x_min': -10.0,  # used to generate bins for 
    # calculate_dN_dx_using_dN_dxtdeta function
    'bin_dx': 0.5,  # used to generate bins 
    # for calculate_dN_dx_using_dN_dxtdeta function
    'bin_x_max': 10.0,  # used to generate bins for 
    # calculate_dN_dx_using_dN_dxtdeta function
    'calculate_dN_dphi': 0,  # Output dN_dphi table. Only applicable 
    # if calculate_vn parameter is set to 1.
    'calculate_dN_deta': 1,  # Output dN_deta table. Only applicable 
    # if MC_sampling parameter is set to 1.
    'calculate_dN_dxt': 1,  # Output dN_dxt table. Only applicable 
    # if MC_sampling parameter is set to 1.
    'output_dN_dxtdy_4all': 0,  # Output dN_dxtdy table. Only applicable 
    # if MC_sampling parameter is set to 2.
}

# hadronic afterburner toolkit
hadronic_afterburner_toolkit_dict = {
    'echo_level': 9,  # control the mount of print messages
    'read_in_mode': 9,  # read the binary iSS particle records
    # 0: reads outputs from OSCAR outputs
    # 1: reads outputs from UrQMD outputs
    # 2: reads outputs from zipped UrQMD outputs
    # 21: reads outputs from binary UrQMD outputs
    # 3: reads outputs from Sangwook's UrQMD outputs
    #    (without header lines)
    # 4: reads outputs from UrQMD 3.3p2 outputs
    # 10: reads gzipped iSS particle records
    'ecoOutput': 1,  # 1: only save Qn without errorbars
    'analyze_flow': 1,  # 0/1: flag to perform flow analysis
    'analyze_HBT': 0,  # 0/1: flag to perform HBT analysis
    'analyze_balance_function': 0,  # 0/1: flag to analyze Balance function
    'analyze_ebe_yield': 0,  # 0/1: flag to analyze ebe dis. of particle yield
    'collect_neutral_particles': 0,  # include neutral particle observables
    'read_in_real_mixed_events': 0,  # 0/1: read in real mixed events
    'randomSeed': -1,
    'particle_monval': 211,  # particle Monte-Carlo number
    'distinguish_isospin':
        1,  # flag whether to distinguish the isospin of particles
    'event_buffer_size': 100000,  # the number of events read in at once
    'resonance_weak_feed_down_flag': 0,  # include weak feed down contribution
    'resonance_feed_down_flag': 0,  # perform resonance feed down
    'resonance_decay_parallel': 0,
    # (will read in all hadrons and filter particle
    #  after decays are performed)
    'select_resonances_flag':
        0,  # perform resonance decays only for selected particle species
    'resonance_weak_feed_down_Sigma_to_Lambda_flag':
        0,  # include weak feed down contribution
    # turn on only for Lambda (monval=3122)
    # for Sigma^0 -> Lambda + gamma
    'net_particle_flag': 0,  # flag to collect net particle yield distribution
    # Parameters for single particle spectra and vn
    'rapidity_shift': 0.,
    'readRapidityShiftFromFile': 0,
    'order_max':
        10,  # the maximum harmonic order (= order_max - 1 ) of anisotropic flow
    # for charged hadron; order_max = 6 for identified particles
    'compute_correlation': 0,  # flag to compute correlation function
    'flag_charge_dependence':
        0,  # flag to compute charge dependence correlation
    'compute_corr_rap_dep':
        0,  # flag to compute the rapidity dependent multi-particle correlation
    'npT': 41,  # number of pT points for pT-differential spectra and vn
    'pT_min': 0.05,  # the minimum value of transverse momentum (GeV)
    'pT_max': 4.05,  # the maximum value of transverse momentum (GeV)
    'rap_min':
        -0.5,  # minimum value of rapidity integration range for mid-rapidity observables 
    'rap_max':
        0.5,  # maximum value of rapidity integration range for mid-rapidity observables 
    'rap_type': 1,  # 0: for pseudo-rapidity; 1: for rapidity
    'rapidity_distribution': 1,  # 1: output particle rapidity distribution 
    'output_rapidity_covariance':
        0,  # 1: output dN/dy and dN/deta bin-count covariance matrices
    # (only effective when rapidity_distribution == 1)
    'n_rap': 141,  # numpber of points in rapidity distr.
    'rapidity_dis_min': -7.0,  # minimum value of particle rapidity distribution
    'rapidity_dis_max': 7.0,  # maximum value of particle rapidity distribution
    'vn_rapidity_dis_pT_min':
        0.20,  # the minimum value of pT for vn rap. distr.
    'vn_rapidity_dis_pT_max': 3.0,  # the maximum value of pT for vn rap. distr.
    'rapidityPTDistributionFlag': 0,  # output Qn vectors in (eta, pT)
    'pidwithRapidityPTDistribution': 0,
    'pidwithPseudoRapCuts': 0,  # Analyze pid particles Qn vectors with
    # pseudo-rapidity cuts in additional to the
    # default rapidity cuts
    'check_spatial_dis': 0,  # flag to check dN/dtau distribution
    'intrinsic_detas': 0.1,  # deta_s in the output samples
    'intrinsic_dtau': 0.01,  # dtau in the output samples
    'intrinsic_dx': 0.1,  # dx in the output samples
    # Parameters for HBT correlation functions
    'hbt_raw_output': 1,  # write raw correlation counts
    'long_comoving_boost':
        1,  # whether qlong will be boost by the pair velocity
    'needed_number_of_pairs': 30000000,  # number of pairs for eack K point
    'number_of_oversample_events':
        100,  # number of the combined events in the numerator
    'number_of_mixed_events':
        50,  # number of the mixed events in the denorminator
    'invariant_radius_flag': 0,  # 0: compute 3D HBT correlation function
    # 1: compute 1D HBT correlation function for q_inv
    'azimuthal_flag':
        0,  # 0: compute the azimuthal averaged HBT correlation function
    # 1: compute azimuthal dependent HBT correlation function
    'kT_differenitial_flag':
        1,  # 0: integrate the pair momentum k_T over  a given kT range for correlation function
    # 1: compute the correlation function at each specifiec kT point
    'n_KT': 5,  # number of the pair momentum k_T to calculate
    'KT_min': 0.15,  # minimum value of the pair momentum k_T 
    'KT_max': 0.55,  # maximum value of the pair momentum k_T 
    'n_Kphi': 48,  # number of the azimuthal angles for the pair momentum k_T
    # (range is assumed to be from 0 to 2*pi)
    'HBTrap_min': -0.5,  # minimum accept rapidity for particle pair
    'HBTrap_max': 0.5,  # maximum accept rapidity for particle pair
    'qnpts':
        31,  # number of points for momentum q (difference of the pair momentum) for correlaction function
    'q_min': -0.15,  # minimum value for momentum q (GeV)
    'q_max': 0.15,  # maximum value for momentum q (GeV)
    'reject_decay_flag': 0,  # reject particles from resonance decays
    # 0: no rejection
    # 1: reject particles from all decay channels
    # 2: reject particles only from long lived resonance decays (future)
    'tau_reject': 10.,  # reject decay particle whose tau_f > tau_reject
    # only effective when reject_decay_flag == 2
    # options for calculting Balance function
    'particle_alpha': 9998,  # monte carlo number for particle alpha
    'particle_beta': -9998,  # monte carlo number for particle beta
    'Bnpts': 21,  # number of bins for the balance function
    'Brap_max': 2.0,  # the maximum \Delta y rapidity for balance function
    'BpT_min': 0.2,  # the minimum pT cut for particles used in balance function
    'BpT_max': 3.0,  # the maximum pT cut for particles used in balance function
}

Parameters_list = [(ipglasma_dict, "input", 3), (kompost_dict, "setup.ini", 4),
                   (mcglauber_dict, "input", 0),
                   (music_dict, "music_input_mode_2", 2),
                   (photon_dict, "photonParameters.input", 1),
                   (iss_dict, "iSS_parameters.dat", 1),
                   (hadronic_afterburner_toolkit_dict, "parameters.dat", 1)]

path_list = [
    'model_parameters/IPGlasma/', 'model_parameters/KoMPoST/',
    'model_parameters/3dMCGlauber/', 'model_parameters/MUSIC/',
    'model_parameters/photonEmission_hydroInterface/', 'model_parameters/iSS/',
    'model_parameters/hadronic_afterburner_toolkit/'
]


# Settings that follow from others: KoMPoST reads the grid and the time of
# the IPGlasma output from its setup file, and MUSIC the time of its initial
# condition from Initial_time_tau_0, not from the files. The values the user
# file and the parameter file set for them explicitly, and the IPGlasma and
# KoMPoST settings of the user file before a parameter file changes them
# (set by update_parameters_dict and update_parameters_bayesian)
user_explicit_values = {}
file_explicit_values = {}
user_level_settings = {}


# photon_dict parameters that MUSIC takes from its own EM_ settings
photon_dict_music_keys = {
    'np': 'EM_np',
    'nphi': 'EM_nphi',
    'nrapidity': 'EM_nrapidity',
    'nMInv': 'EM_nMInv',
    'norder': 'EM_vnOrder',
    'alpha_s': 'EMRate_alphaS',
    'turn_on_dilepton': 'EM_turn_on_dilepton',
    'dilepton_rate_order': 'EM_dilepton_rate_order',
    'photon_q_i': 'EM_photon_q_i',
    'photon_q_f': 'EM_photon_q_f',
    'photon_y_i': 'EM_photon_y_i',
    'photon_y_f': 'EM_photon_y_f',
    'delta_y_max': 'EM_delta_y_max',
    'dilepton_mass_i': 'EM_dilepton_mass_i',
    'dilepton_mass_f': 'EM_dilepton_mass_f',
    'dilepton_y_i': 'EM_dilepton_y_i',
    'dilepton_y_f': 'EM_dilepton_y_f',
    'dileptonType': 'EM_dileptonType',
    'turn_on_muB': 'EM_turn_on_muB',
    'HydroinfoVisflag': 'EM_include_viscosity',
    'T_sw_low': 'EM_Rate_T_sw',
    'T_sw_high': 'EM_Rate_T_sw_high',
}
# the photon_dict parameters that the user file and the parameter file set
# (set by update_parameters_dict and update_parameters_bayesian)
explicit_photon_keys = set()


def derived_settings(ipglasma, t_out):
    """The KoMPoST and MUSIC settings that follow from the IPGlasma output
    and from tOut of KoMPoST, as {(dictionary, section, key): value}"""
    derived = {}
    if initial_state_type == "IPGlasma+KoMPoST":
        if ipglasma['type'] == "self":
            ns = ipglasma['sizeOutput']
            for key, val in (('Ns', ns), ('afm', ipglasma['LOutput']/ns),
                             ('xSTART', 0), ('xEND', ns - 1), ('ySTART', 0),
                             ('yEND', ns - 1)):
                derived[('kompost', 'EventInput', key)] = val
            derived[('kompost', 'KoMPoSTInputs', 'tIn')] = ipglasma['maxTime']
        derived[('music', '', 'Initial_time_tau_0')] = t_out
    elif initial_state_type == "IPGlasma" and ipglasma['type'] == "self":
        derived[('music', '', 'Initial_time_tau_0')] = ipglasma['maxTime']
    return derived


def derived_from(name):
    """What a derived setting follows from, for the messages"""
    if name[2] == 'tIn':
        return "maxTime of IPGlasma"
    if name[0] == 'kompost':
        return "LOutput and sizeOutput of IPGlasma"
    if initial_state_type == "IPGlasma+KoMPoST":
        return "tOut of KoMPoST"
    return "maxTime of IPGlasma"


def check_centrality_bins(averaged):
    """Stop if averaged_source_centrality_bins is not a list of bins
    [cenMin, cenMax] with cenMin < cenMax, or if the run would not use it"""
    bins = control_dict['averaged_source_centrality_bins']
    if bins is None:
        return
    if not averaged or mcglauber_dict['database_name'] != "self":
        sys.exit("\U0001F6AB  averaged_source_centrality_bins needs MUSIC's "
                 "Initial_profile 132 and database_name self in "
                 "mcglauber_dict.")
    if not isinstance(bins, (list, tuple)) or len(bins) == 0:
        sys.exit("\U0001F6AB  averaged_source_centrality_bins must be a list "
                 "of bins [cenMin, cenMax], e.g. [[0, 20], [20, 40]] "
                 "(it is {}).".format(bins))
    for cen_bin in bins:
        if (not isinstance(cen_bin, (list, tuple)) or len(cen_bin) != 2
                or not all(isinstance(cen, (int, float)) for cen in cen_bin)
                or not 0 <= cen_bin[0] < cen_bin[1] <= 100):
            sys.exit("\U0001F6AB  Every bin of averaged_source_centrality_bins "
                     "must be [cenMin, cenMax] with 0 <= cenMin < cenMax <= "
                     "100 (a bin is {}).".format(cen_bin))


def configure_event_averaged_source():
    """MUSIC's Initial_profile 132 reads the event-averaged string source
    that 3dMCGlauber writes with event_averaged_source = 1. Switch it on, and
    set the string source settings of 3dMCGlauber from MUSIC's, so that the
    averaged source is the one MUSIC's own string source would deposit."""
    averaged = music_dict.get('Initial_profile') == 132
    check_centrality_bins(averaged)
    if not averaged:
        if (initial_state_type.startswith("3DMCGlauber")
                and int(mcglauber_dict['event_averaged_source']) != 0):
            sys.exit("\U0001F6AB  event_averaged_source = {} needs MUSIC's "
                     "Initial_profile 132 (it is {}).".format(
                         mcglauber_dict['event_averaged_source'],
                         music_dict.get('Initial_profile')))
        return
    if initial_state_type != "3DMCGlauber_dynamical":
        sys.exit("\U0001F6AB  Initial_profile 132 needs initial_state_type "
                 "3DMCGlauber_dynamical (it is {}).".format(initial_state_type))
    if mcglauber_dict['database_name'] not in ("self", "fixCentrality"):
        sys.exit("\U0001F6AB  Initial_profile 132 averages events that "
                 "3dMCGlauber generates in the job: set database_name to self "
                 "(centrality bins from the job number) or fixCentrality "
                 "(cenMin, cenMax).")
    if music_dict['Initial_Distribution_input_filename'] != (
            AVERAGED_SOURCE_MUSIC_FILE):
        sys.exit("\U0001F6AB  With Initial_profile 132 the driver stages the "
                 "averaged source as {}; remove "
                 "Initial_Distribution_input_filename = {}.".format(
                     AVERAGED_SOURCE_MUSIC_FILE,
                     music_dict['Initial_Distribution_input_filename']))
    nev = mcglauber_dict['averaged_source_nev']
    if int(nev) != nev or nev < 1:
        sys.exit("\U0001F6AB  averaged_source_nev must be a positive integer "
                 "(it is {}).".format(nev))
    mcglauber_dict['averaged_source_nev'] = int(nev)
    if ('event_averaged_source' in explicit_mcglauber_keys
            and int(mcglauber_dict['event_averaged_source']) != 1):
        sys.exit("\U0001F6AB  Initial_profile 132 needs "
                 "event_averaged_source = 1 in 3dMCGlauber (it is {}).".format(
                     mcglauber_dict['event_averaged_source']))
    mcglauber_dict['event_averaged_source'] = 1
    for glauber_key, music_key in averaged_source_music_keys.items():
        value = music_dict[music_key]
        if (glauber_key in explicit_mcglauber_keys
                and float(mcglauber_dict[glauber_key]) != float(value)):
            sys.exit("\U0001F6AB  mcglauber_dict {} = {} differs from "
                     "music_dict {} = {}. With Initial_profile 132 the "
                     "averaged source is made with MUSIC's setting; remove "
                     "it from mcglauber_dict.".format(
                         glauber_key, mcglauber_dict[glauber_key], music_key,
                         value))
        mcglauber_dict[glauber_key] = value


def set_derived_settings():
    """Sets the KoMPoST and MUSIC settings that follow from the IPGlasma
    output and from tOut of KoMPoST. A value that the user file sets for them
    must fit the user file's own settings, and one that the parameter file
    sets must fit the final settings; a parameter file that changes e.g.
    maxTime moves the settings that follow from it. Also sets the 3dMCGlauber
    settings of an event-averaged source (Initial_profile 132)."""
    configure_event_averaged_source()
    derived = derived_settings(ipglasma_dict,
                               kompost_dict['KoMPoSTInputs']['tOut'])
    if not derived:
        return
    if (ipglasma_dict['type'] == "self"
            and ipglasma_dict['inverseQsForMaxTime'] != 0):
        sys.exit("\U0001F6AB  inverseQsForMaxTime {}: the final time of "
                 "IPGlasma changes from event to event, but {} starts all "
                 "events at the same time. Use inverseQsForMaxTime 0.".format(
                     ipglasma_dict['inverseQsForMaxTime'],
                     "KoMPoST" if initial_state_type == "IPGlasma+KoMPoST"
                     else "MUSIC"))
    user_derived = derived_settings(user_level_settings['ipglasma'],
                                    user_level_settings['tOut'])
    for where, explicit, expected in (
            ("the user file", user_explicit_values, user_derived),
            ("the parameter file", file_explicit_values, derived)):
        for name, val in expected.items():
            if (name in explicit
                    and abs(explicit[name] - val) > 1e-6*abs(val) + 1e-12):
                sys.exit("\U0001F6AB  {} {} in {} does not fit the {}, from "
                         "which it follows ({}). Remove it, or change the {} "
                         "instead.".format(
                             name[2], explicit[name], where,
                             derived_from(name), val, derived_from(name)))
    for (dictionary, section, key), val in derived.items():
        if dictionary == 'kompost':
            kompost_dict[section][key] = val
        else:
            music_dict[key] = val


# the dictionaries of the modules, whose parameters a user file may set even
# if the master does not have them; control_dict holds the parameters of the
# framework, and a user file may only set those of the master
module_dict_names = ("ipglasma_dict", "kompost_dict", "mcglauber_dict",
                     "music_dict", "photon_dict", "iss_dict",
                     "hadronic_afterburner_toolkit_dict")

# the user file, its initial state and the keys of its module dictionaries
# (set by update_parameters_dict), which a parameter file may set
user_file = ""
initial_state_type = ""
user_parameter_keys = set()
# the mcglauber_dict keys that the user file or the parameter file sets
explicit_mcglauber_keys = set()

# Initial_profile 132: MUSIC reads the event-averaged string source of
# 3dMCGlauber. The source must be made with MUSIC's string source settings:
# {3dMCGlauber key: MUSIC key}
averaged_source_music_keys = {
    'string_source_sigma_x': 'string_source_sigma_x',
    'string_source_sigma_eta': 'string_source_sigma_eta',
    'stringTransverseShiftFrac': 'stringTransverseShiftFrac',
    'string_tilt_update': 'string_tilt_update',
    'stringPreEqFlowFactor': 'stringPreEqFlowFactor',
    'baryon_rest_mass': 'string_baryon_rest_mass',
    'electric_charge_rest_mass': 'string_charge_rest_mass',
}
AVERAGED_SOURCE_MUSIC_FILE = "initial/event_averaged_source.dat"


def dictionary_keys(dictionaries):
    """The parameter names of the dictionaries: their keys, and for the
    sections of kompost_dict the keys in the section, not its name"""
    keys = set()
    for dictionary in dictionaries:
        for key, val in dictionary.items():
            if isinstance(val, dict):
                keys.update(val.keys())
            else:
                keys.add(key)
    return keys


def update_parameters_dict(par_dict_path, ran_seed):
    """This function update the parameters dictionaries with user's settings"""
    if not par_dict_path.endswith(".py"):
        par_dict_path += ".py"
    module_name = path.splitext(path.basename(par_dict_path))[0]
    spec = importlib.util.spec_from_file_location(module_name, par_dict_path)
    parameters_dict = importlib.util.module_from_spec(spec)
    previous_module = sys.modules.get(module_name)
    previous_search_path = sys.path.copy()
    sys.modules[module_name] = parameters_dict
    sys.path.insert(0, path.dirname(par_dict_path))
    try:
        spec.loader.exec_module(parameters_dict)
    finally:
        sys.path[:] = previous_search_path
        if previous_module is None:
            sys.modules.pop(module_name, None)
        else:
            sys.modules[module_name] = previous_module
    unknown_control_keys = sorted(
        set(parameters_dict.control_dict) - set(control_dict))
    if unknown_control_keys:
        sys.exit("\U0001F6AB  {} in control_dict of {} {} no parameter of "
                 "the framework (control_dict of "
                 "config/parameters_dict_master.py).".format(
                     ", ".join(unknown_control_keys), par_dict_path,
                     "is" if len(unknown_control_keys) == 1 else "are"))
    control_dict.update(parameters_dict.control_dict)
    for name in module_dict_names:
        if not hasattr(parameters_dict, name):
            setattr(parameters_dict, name, {})
    # IP-Glasma rejects its old names, but only when a job runs
    old_names = []
    for key in getattr(parameters_dict, "ipglasma_dict", {}):
        if key in ipglasma_old_keys_without_equivalent:
            old_names.append("{} (replaced by {})".format(
                key, ipglasma_old_keys_without_equivalent[key]))
        elif key in ipglasma_old_key_names:
            old_names.append("{} (renamed to {})".format(
                key, ipglasma_old_key_names[key]))
    if old_names:
        sys.exit("\U0001F6AB  ipglasma_dict of {} uses old names of IP-Glasma "
                 "parameters: {}.".format(par_dict_path, "; ".join(old_names)))
    global user_file, initial_state_type
    user_file = par_dict_path
    initial_state_type = control_dict['initial_state_type']
    # before the settings below change them
    user_music = getattr(parameters_dict, "music_dict", {})
    if 'Initial_time_tau_0' in user_music:
        user_explicit_values[('music', '', 'Initial_time_tau_0')] = (
            user_music['Initial_time_tau_0'])
    for section, values in getattr(parameters_dict, "kompost_dict",
                                   {}).items():
        for key, val in values.items():
            user_explicit_values[('kompost', section, key)] = val
    user_parameter_keys.update(dictionary_keys(
        getattr(parameters_dict, name) for name in module_dict_names
        if isinstance(getattr(parameters_dict, name, None), dict)))
    initial_condition_type = initial_state_type
    if initial_condition_type in ("IPGlasma", "IPGlasma+KoMPoST"):
        ipglasma_dict.update(parameters_dict.ipglasma_dict)

        # set random seed (-1 draws a random seed)
        ipglasma_dict['seed'] = ran_seed

        if 'Initial_profile' not in parameters_dict.music_dict:
            parameters_dict.music_dict['Initial_profile'] = 9
        if 'Initial_Distribution_input_filename' not in parameters_dict.music_dict:
            parameters_dict.music_dict[
                'Initial_Distribution_input_filename'] = (
                    'initial/epsilon-u-Hydro.dat')
        if 'boost_invariant' not in parameters_dict.music_dict:
            parameters_dict.music_dict['boost_invariant'] = 1

        if 'Include_Rhob_Yes_1_No_0' not in parameters_dict.music_dict:
            parameters_dict.music_dict['Include_Rhob_Yes_1_No_0'] = 0
        if initial_condition_type == "IPGlasma+KoMPoST":
            # update KoMPoST parameters
            for subdict in parameters_dict.kompost_dict:
                kompost_dict.setdefault(subdict, {}).update(
                    parameters_dict.kompost_dict[subdict])
            parameters_dict.music_dict['s_factor'] = 1.0
            parameters_dict.music_dict['Initial_time_tau_0'] = (
                kompost_dict['KoMPoSTInputs']['tOut'])
    else:
        mcglauber_dict.update(parameters_dict.mcglauber_dict)
        explicit_mcglauber_keys.update(parameters_dict.mcglauber_dict)

        mcglauber_dict['seed'] = ran_seed  # set random seed

        if 'Initial_profile' not in parameters_dict.music_dict:
            parameters_dict.music_dict['Initial_profile'] = 13
        if 'Initial_Distribution_input_filename' not in parameters_dict.music_dict:
            parameters_dict.music_dict[
                'Initial_Distribution_input_filename'] = (
                    AVERAGED_SOURCE_MUSIC_FILE
                    if parameters_dict.music_dict['Initial_profile'] == 132 else
                    'initial/strings.dat')
        if 'boost_invariant' not in parameters_dict.music_dict:
            parameters_dict.music_dict['boost_invariant'] = 0

        if 'Include_Rhob_Yes_1_No_0' not in parameters_dict.music_dict:
            parameters_dict.music_dict['Include_Rhob_Yes_1_No_0'] = 1

    if parameters_dict.music_dict['boost_invariant'] == 1:
        parameters_dict.iss_dict['hydro_mode'] = 1
    else:
        parameters_dict.iss_dict['hydro_mode'] = 2

    music_dict.update(parameters_dict.music_dict)

    if 'photon_dict' in dir(parameters_dict):
        photon_dict.update(parameters_dict.photon_dict)
        explicit_photon_keys.update(parameters_dict.photon_dict)

    iss_dict.update(parameters_dict.iss_dict)
    iss_dict['randomSeed'] = ran_seed
    iss_dict['number_of_particles_needed'] = (int(
        iss_dict['number_of_particles_needed']/10))
    hadronic_afterburner_toolkit_dict.update(
        parameters_dict.hadronic_afterburner_toolkit_dict)
    hadronic_afterburner_toolkit_dict['randomSeed'] = ran_seed
    user_level_settings['ipglasma'] = dict(ipglasma_dict)
    user_level_settings['tOut'] = kompost_dict['KoMPoSTInputs']['tOut']


def configure_afterburner():
    """Set the sampler and analysis options required for the particle handoff."""
    afterburner = str(control_dict['afterburner_type']).lower()
    sampler_types = {'decay': 0, 'urqmd': 1, 'smash': 2, 'jam': 3}
    if afterburner not in sampler_types:
        raise ValueError(f"Unknown afterburner type: {afterburner}")

    formats = ('use_binary_format', 'use_gzip_format', 'use_OSCAR_format',
               'use_UrQMD_format')
    if afterburner == 'smash':
        iss_dict.update({name: int(name == 'use_binary_format')
                         for name in formats})
        # MUSIC EOS 9 uses an UrQMD hadron gas. EOS 91 uses a SMASH hadron gas.
        if music_dict['EOS_to_use'] == 9:
            if 'EOS_to_use' in user_parameter_keys:
                print("Warning: MUSIC EOS_to_use = 9 is incompatible with SMASH. "
                      "Switching to EOS_to_use = 91.", file=sys.stderr)
            music_dict['EOS_to_use'] = 91

    enabled = [name for name in formats if iss_dict[name] != 0]
    if len(enabled) > 1:
        raise ValueError("Multiple iSS output formats enabled: "
                         + ", ".join(enabled))
    read_modes = {'use_binary_format': 9, 'use_gzip_format': 10}
    if not enabled or enabled[0] not in read_modes:
        raise ValueError("Enable exactly one supported iSS output format: "
                         "use_binary_format or use_gzip_format")

    iss_dict.update(afterburner_type=sampler_types[afterburner],
                    run_urqmd_in_memory=int(afterburner == 'urqmd'),
                    run_smash_in_memory=int(afterburner == 'smash'),
                    run_jam_in_memory=int(afterburner == 'jam'),
                    perform_decays=int(afterburner == 'decay'))
    if afterburner == 'jam':
        if hadronic_afterburner_toolkit_dict['resonance_weak_feed_down_flag']:
            raise ValueError("JAM analysis requires a JAM weak-decay table "
                             "when resonance_weak_feed_down_flag is enabled")
    if (afterburner != 'decay' and iss_dict['randomSeed'] == 0
            and iss_dict[f'{afterburner}_seed'] == -1):
        # All in-memory transports require a positive inherited seed.
        iss_dict['randomSeed'] = 1
    if (iss_dict['MC_sampling'] == 5
            and iss_dict['sample_upto_desired_particle_number'] == 1):
        iss_dict['sample_upto_desired_particle_number'] = 0
        repetitions = iss_dict['number_of_repeated_sampling']
        print("Warning: Microcanonical sampling does not yet support "
              "sample_upto_desired_particle_number = 1. "
              "Setting sample_upto_desired_particle_number = 0 and using "
              f"number_of_repeated_sampling = {repetitions}.",
              file=sys.stderr)
    hadronic_afterburner_toolkit_dict['read_in_mode'] = read_modes[enabled[0]]


def configure_polarization():
    """Use the effective sampling configuration after parameter overrides."""
    if (control_dict['compute_polarization']
            or iss_dict['calculate_polarization'] == 1):
        control_dict['compute_polarization'] = True
        iss_dict['calculate_polarization'] = 1
        music_dict['output_vorticity'] = 1


def configure_photon_emission():
    """MUSIC computes the thermal photons and dileptons in memory during the
    hydrodynamic evolution; the photon_dict settings that a user file or a
    parameter file sets for its EM_ settings are passed on to them."""
    if (control_dict['compute_photon_emission']
            or music_dict['turn_on_EM_emission'] == 1):
        control_dict['compute_photon_emission'] = True
        music_dict['turn_on_EM_emission'] = 1
    # MUSIC before 355d0b1 called EM_vnOrder EM_norder
    if 'EM_norder' in music_dict:
        value = music_dict.pop('EM_norder')
        if 'EM_vnOrder' in user_parameter_keys:
            print("Warning: music_dict EM_norder = {} is replaced by "
                  "EM_vnOrder = {}.".format(value, music_dict['EM_vnOrder']),
                  file=sys.stderr)
        else:
            print("Warning: music_dict EM_norder is now EM_vnOrder; using "
                  "EM_vnOrder = {}.".format(value),
                  file=sys.stderr)
            music_dict['EM_vnOrder'] = value
            user_parameter_keys.add('EM_vnOrder')
    for key in sorted(explicit_photon_keys & set(photon_dict_music_keys)):
        music_key = photon_dict_music_keys[key]
        if music_key in user_parameter_keys:
            if music_dict[music_key] != photon_dict[key]:
                print("Warning: photon_dict {} = {} is replaced by music_dict "
                      "{} = {}.".format(key, photon_dict[key], music_key,
                                        music_dict[music_key]),
                      file=sys.stderr)
            continue
        music_dict[music_key] = photon_dict[key]
    if (music_dict['turn_on_EM_emission'] == 1
            and music_dict['EM_nphi'] < 2*music_dict['EM_vnOrder'] - 1):
        raise ValueError("EM_nphi = {} cannot resolve EM_vnOrder = {}: MUSIC "
                         "needs EM_nphi >= 2*EM_vnOrder - 1.".format(
                             music_dict['EM_nphi'], music_dict['EM_vnOrder']))


# IP-Glasma parameters in parameter files may use the names of IP-Glasma
# before 2.0
ipglasma_old_key_names = {
    'Projectile': 'projectile', 'Target': 'target', 'bmin': 'bMin',
    'bmax': 'bMax', 'SigmaNN': 'sigmaNN', 'roots': 'sqrtS',
    'maxtime': 'maxTime', 'UVdamp': 'UVDamp', 'Jacobianm': 'jacobianMass',
    'QsmuRatio': 'QsMuRatio', 'SubNucleonParamSet': 'posteriorSet',
    'subNucleonParamSet': 'posteriorSet',
    'useFluctuatingx': 'useFluctuatingX', 'xFromThisFactorTimesQs': 'xQsFactor',
    'muZero': 'mu0', 'runWith0Min1Avg2MaxQs': 'runWithQs',
    'runWithThisFactorTimesQs': 'runningCouplingQsFactor',
    'runWithkt': 'runWithKt',
    'samplebFromLinearDistribution': 'sampleBFromLinearDistribution',
    'averageOverThisManyNuclei': 'nucleiToAverage',
    'setWSDeformParams': 'useInputWSParams', 'R_WS': 'radiusWS',
    'a_WS': 'diffusenessWS', 'dR_np': 'deltaRnp', 'da_np': 'deltaAnp',
    'force_dmin_flag': 'forceDMin', 'd_min': 'dMin',
    'mu0_jimwlk': 'jimwlkMu0', 'Lambda_QCD_jimwlk': 'jimwlkLambdaQCD',
    'm_jimwlk': 'jimwlkMass', 'alphas_jimwlk': 'jimwlkAlphaS',
    'Ds_jimwlk': 'jimwlkDs', 'jimwlk_ic_x': 'jimwlkInitialX',
    'useConstituentQuarkProton': 'Nq',
}


# IP-Glasma parameters of the versions before 2.0 that have no one-to-one
# equivalent; a parameter file that sets them stops the job generation
# the posterior tables of IP-Glasma replaced subNucleonParamType
posterior_file_hint = (
    "posteriorFile (0: none, 1: tables/posterior_jpsi_2202.01998_Nq_free.csv, "
    "2: tables/posterior_jpsi_2202.01998_Nq_3.csv, "
    "4: tables/posterior5020_Nq3.csv)")
ipglasma_old_keys_without_equivalent = {
    'Rapidity': "projectileX and targetX (= 0.01*exp(-Rapidity) for fixed x)",
    'RapidityA': "projectileX (= 0.01*exp(-RapidityA) for fixed x)",
    'RapidityB': "targetX (= 0.01*exp(-RapidityB) for fixed x)",
    'x_projectile_jimwlk': "projectileX (the final x with JIMWLK)",
    'x_target_jimwlk': "targetX (the final x with JIMWLK)",
    'writeOutputs': "writeHydro, writeJazma and writeTmunu",
    'useTimeForSeed': "the -seed argument (-1 draws a random seed)",
    'g2mu': "g2muGeV (in GeV)",
    'SubNucleonParamType': posterior_file_hint,
    'subNucleonParamType': posterior_file_hint,
}


# IP-Glasma parameters with integer values (from the defaults above, before a
# user dictionary changes them)
ipglasma_integer_keys = [
    key for key, val in ipglasma_dict.items() if isinstance(val, int)]
# and with text values (e.g. posteriorFile), which parameter files cannot set
ipglasma_text_keys = [
    key for key, val in ipglasma_dict.items() if isinstance(val, str)]


def set_ipglasma_parameter(key, val, bayes_file):
    """Sets an IP-Glasma parameter from a parameter file, with the type of
    its default (IP-Glasma 2.0 rejects 1.0 for an integer)."""
    if key == 'nucleonModel':
        sys.exit("\U0001F6AB  The parameter file {} sets nucleonModel. Choose "
                 "the nucleon model in the user dictionary.".format(bayes_file))
    if key == 'Nq':
        # Nq (useConstituentQuarkProton before 2.0) no longer switches the
        # nucleon model: it is chosen with nucleonModel in the user dictionary
        model = ipglasma_dict['nucleonModel']
        if (model == "gaussian") != (float(val) <= 0):
            sys.exit("\U0001F6AB  Nq {} in the parameter file {} does not fit "
                     "nucleonModel {}. Set nucleonModel in the user "
                     "dictionary.".format(val, bayes_file, model))
        if model == "gaussian":
            return
    if key in ipglasma_text_keys:
        text_parameter_error(key, bayes_file)
    if key in ipglasma_integer_keys:
        if not float(val).is_integer():
            sys.exit("\U0001F6AB  {} {} in the parameter file {} must be an "
                     "integer.".format(key, val, bayes_file))
        ipglasma_dict[key] = int(float(val))
    else:
        ipglasma_dict[key] = float(val)


def text_parameter_error(key, bayes_file):
    """Stops for a text parameter (e.g. a file name) in a parameter file,
    which sets numbers; the job scripts read e.g. the KoMPoST file names
    from the user file"""
    sys.exit("\U0001F6AB  {} in the parameter file {} is a text parameter, "
             "which a parameter file cannot set: set it in the user "
             "file.".format(key, bayes_file))


def number_value(key, val, current, bayes_file):
    """The value of a parameter file as a float (3D-Glauber, MUSIC, iSS and
    the afterburner), unless the parameter is text"""
    if isinstance(current, str):
        text_parameter_error(key, bayes_file)
    return float(val)


def parameter_value(key, val, default, bayes_file):
    """The value of a parameter file, with the type of the parameter's
    current value (KoMPoST and photon parameters)"""
    if isinstance(default, str):
        text_parameter_error(key, bayes_file)
    if isinstance(default, int):
        if not float(val).is_integer():
            sys.exit("\U0001F6AB  {} {} in the parameter file {} must be an "
                     "integer.".format(key, val, bayes_file))
        return int(float(val))
    return float(val)


def update_parameters_bayesian(bayes_file):
    """Sets the parameters of a parameter file, one "key value" per line.
    Each key must be a parameter of a module dictionary of the user file, so
    that a misspelled key cannot leave its parameter unchanged for every
    design point"""
    not_in_user_file = []
    framework_keys = []
    keys_set = set()
    parfile = open(bayes_file, "r")
    for line in parfile:
        if line.strip() == "":
            continue
        key, val = line.split()
        if key in control_dict:
            # the job scripts read these from the user file itself
            framework_keys.append(key)
            continue

        if key in ipglasma_old_keys_without_equivalent:
            sys.exit("\U0001F6AB  {} in the parameter file {} is no longer a "
                     "parameter of IP-Glasma. Use {} instead.".format(
                         key, bayes_file,
                         ipglasma_old_keys_without_equivalent[key]))
        ipglasma_key = ipglasma_old_key_names.get(key, key)
        if (key not in user_parameter_keys
                and ipglasma_key not in user_parameter_keys):
            not_in_user_file.append(key)
            continue

        keys_set.add(key)
        paramApplied = False
        if ipglasma_key in ipglasma_dict.keys():
            set_ipglasma_parameter(ipglasma_key, val, bayes_file)
            paramApplied = True

        if key in mcglauber_dict.keys():
            mcglauber_dict[key] = number_value(key, val, mcglauber_dict[key],
                                               bayes_file)
            explicit_mcglauber_keys.add(key)
            paramApplied = True

        for section_name, section in kompost_dict.items():
            if key in section:
                section[key] = parameter_value(key, val, section[key],
                                               bayes_file)
                file_explicit_values[('kompost', section_name, key)] = (
                    section[key])
                paramApplied = True

        if key in music_dict.keys():
            music_dict[key] = number_value(key, val, music_dict[key],
                                           bayes_file)
            file_explicit_values[('music', '', key)] = music_dict[key]
            paramApplied = True

        if key in photon_dict.keys():
            photon_dict[key] = parameter_value(key, val, photon_dict[key],
                                               bayes_file)
            explicit_photon_keys.add(key)
            paramApplied = True

        if key in iss_dict.keys():
            iss_dict[key] = number_value(key, val, iss_dict[key], bayes_file)
            paramApplied = True

        if key in hadronic_afterburner_toolkit_dict.keys():
            hadronic_afterburner_toolkit_dict[key] = number_value(
                key, val, hadronic_afterburner_toolkit_dict[key], bayes_file)
            paramApplied = True

        if not paramApplied:
            # a parameter of a module this run does not use, e.g. of
            # 3D-Glauber in an IP-Glasma run
            print(f"Parameter {key} is not used by this run.")

    messages = []
    if not_in_user_file:
        messages.append(
            "{} {} not in the user file {}. A parameter file can only set "
            "parameters that the user file sets: add {} there (e.g. with "
            "the default value), or correct the name.".format(
                ", ".join(not_in_user_file),
                "is" if len(not_in_user_file) == 1 else "are", user_file,
                "it" if len(not_in_user_file) == 1 else "them"))
    if len(framework_keys) == 1:
        messages.append(
            "{} is a framework parameter (control_dict), which a parameter "
            "file cannot set: set it in the user file.".format(
                framework_keys[0]))
    elif framework_keys:
        messages.append(
            "{} are framework parameters (control_dict), which a parameter "
            "file cannot set: set them in the user file.".format(
                ", ".join(framework_keys)))
    if messages:
        sys.exit("\U0001F6AB  The parameter file {}: {}".format(
            bayes_file, " ".join(messages)))

    # MUSIC's start time follows from the IPGlasma or KoMPoST settings
    # (set_derived_settings); KoMPoST needs s_factor 1
    if initial_state_type == "IPGlasma+KoMPoST" and "s_factor" in keys_set:
        sys.exit("\U0001F6AB  s_factor in the parameter file {}: with "
                 "IPGlasma+KoMPoST, MUSIC starts from KoMPoST with s_factor "
                 "1.".format(bayes_file))


def output_parameters_to_files(workfolder=".", *, quiet=False):
    """This function outputs parameters in dictionaries to files"""
    workfolder = path.abspath(workfolder)
    if not quiet:
        print("\U0001F375  Output input parameter files to {}...".format(
            workfolder))
    for idict, (parameters_dict, fname, itype) in enumerate(Parameters_list):
        output_folder = path.join(workfolder, path_list[idict])
        if not path.exists(output_folder):
            makedirs(output_folder)
        f = open(path.join(output_folder, fname), "w")
        for key_name in parameters_dict:
            if itype in (0, 2):
                f.write("{parameter_name}  {parameter_value}\n".format(
                    parameter_name=key_name,
                    parameter_value=parameters_dict[key_name]))
            elif itype == 1:
                if parameters_dict[key_name] is None:
                    continue  # leave the parameter unset
                f.write("{parameter_name} = {parameter_value}\n".format(
                    parameter_name=key_name,
                    parameter_value=parameters_dict[key_name]))
            elif itype == 3:
                if key_name in ("type", "database_name_pattern"):
                    continue
                if isinstance(parameters_dict[key_name], list):
                    varStr = ",".join(
                        [str(var) for var in parameters_dict[key_name]])
                    f.write(f"{key_name}  {varStr}\n")
                else:
                    f.write("{parameter_name}  {parameter_value}\n".format(
                        parameter_name=key_name,
                        parameter_value=parameters_dict[key_name]))
            elif itype == 4:
                f.write("[{}]\n".format(key_name))
                for subkey_name in parameters_dict[key_name]:
                    f.write("{parameter_name} = {parameter_value}\n".format(
                        parameter_name=subkey_name,
                        parameter_value=parameters_dict[key_name][subkey_name]))
        if itype == 2:
            f.write("EndOfData")
        elif itype == 3:
            f.write("EndOfFile")
        f.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description='\U0000269B Welcome to iEBE-MUSIC parameter master',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('-path',
                        '--path',
                        metavar='',
                        type=str,
                        default='.',
                        help='output folder path')
    parser.add_argument('-par',
                        '--par_dict',
                        metavar='',
                        type=str,
                        default='parameters_dict_user',
                        help='user-defined parameter dictionary filename')
    parser.add_argument('-b',
                        '--bayes_file',
                        metavar='',
                        type=str,
                        default='',
                        help='parameters from bayesian analysis')
    parser.add_argument('-seed',
                        '--random_seed',
                        metavar='',
                        type=int,
                        default=-1,
                        help='input random seed')
    args = parser.parse_args()
    update_parameters_dict(path.abspath(args.par_dict), args.random_seed)
    if args.bayes_file != "":
        update_parameters_bayesian(args.bayes_file)
    set_derived_settings()
    try:
        configure_afterburner()
    except ValueError as error:
        parser.error(str(error))
    configure_polarization()
    configure_photon_emission()
    output_parameters_to_files(args.path)
