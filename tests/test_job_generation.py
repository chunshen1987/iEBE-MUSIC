"""Exercise the native and container generators through their command lines."""

import json
import os
from pathlib import Path
from runpy import run_path
import shutil
from shlex import quote
import subprocess
import sys
import tempfile
from unittest import TestCase

import h5py


ROOT = Path(__file__).resolve().parents[1]


class JobGenerationTests(TestCase):

    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)
        self.package = self.directory / "package with spaces"
        self.work = self.directory / "job folder"
        self.parameters = self.directory / "sample.py.config file.py"
        self.parameters.write_text(
            "control_dict = {'initial_state_type': '3DMCGlauber_dynamical',"
            " 'walltime': '04:12:00'}\n"
            "iss_dict = {'calculate_polarization': 0}\n"
            "hadronic_afterburner_toolkit_dict = {'analyze_HBT': 0}\n")
        self.image = self.directory / "image file.sif"
        self.image.touch()
        self.bin = self.directory / "bin"
        self.bin.mkdir()
        self.environment = os.environ.copy()
        self.environment["PATH"] = f"{self.bin}{os.pathsep}{os.environ['PATH']}"
        for name in ("generate_jobs.py", "generate_singularity_jobs.py"):
            self.copy(name)
        for name in (
                "config/parameters_dict_master.py",
                "Cluster_supports/Anvil/job_MPI_wrapper.py",
                "Cluster_supports/NERSC/job_MPI_wrapper.py",
                "Cluster_supports/OSG/generate_submission_script.py",
                "Cluster_supports/OSG/measure_job_resources.py",
                "Cluster_supports/Roihu/collect_results.sh",
                "Cluster_supports/Roihu/run_apptainer.sh",
                "Cluster_supports/Stampede2/job_MPI_wrapper.py",
                "Cluster_supports/WSUgrid/run_singularity.sh",
                "Cluster_supports/WSUgrid/submit_all_jobs.sh",
                "utilities/collect_events.sh",
                "utilities/collect_events_singularity.sh",
                "utilities/combine_multiple_hdf5.py",
                "utilities/collect_job_results.py",
                "utilities/snapshot_results.py",
                "utilities/job_generation.py",
                "utilities/Pick_EOS_From_File.py",
                "utilities/Pick_QGPviscosity_From_File.py",
                "utilities/IPGlasma_database/fetch_IPGlasma_event_from_hdf5_database.py",
                "utilities/3DMCGlauber_database/fetch_3DMCGlauber_event_from_hdf5_database.py"):
            self.copy(name)
        for name in (
                "3dMCGlauber_code/eps09", "3dMCGlauber_code/tables",
                "MUSIC_code/EOS", "iSS_code/iSS_tables", "MUSIC/initial",
                "hadronic_afterburner_toolkit_code/EOS",
                "hadronic_afterburner_toolkit"):
            (self.package / "codes" / name).mkdir(parents=True, exist_ok=True)
        for name in (
                "3dMCGlauber_code/3dMCGlb.e", "MUSIC_code/MUSIChydro",
                "MUSIC_code/EOS/table.dat", "iSS_code/iSS.e",
                "iSS_code/iSS_tables/pdg-JAM.dat",
                "hadronic_afterburner_toolkit_code/EOS/selected_resonances_list.dat",
                "hadronic_afterburner_toolkit_code/hadronic_afterburner_tools.e",
                "hadronic_afterburner_toolkit_code/ebe_scripts/average_event_spvn_h5.py"):
            self.write(self.package / "codes" / name, "")
        self.write(
            self.package / "codes/hydro_plus_transport_driver.py",
            "import json, sys\n"
            "with open('invocation.json', 'w') as result:\n"
            "    json.dump(sys.argv[1:], result)\n")
        runtime = self.bin / "singularity"
        self.write(runtime, '#!/bin/bash\ntest "$1" = exec || exit 99\n'
                   'test -f "$2" || exit 98\nshift 2\nexec "$@"\n')
        runtime.chmod(0o700)

    def copy(self, name):
        filename = self.package / name
        filename.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / name, filename)

    @staticmethod
    def write(filename, content):
        filename.parent.mkdir(parents=True, exist_ok=True)
        filename.write_text(content)

    def run_command(self, argv, input_text=None):
        return subprocess.run(argv, cwd=self.directory, env=self.environment,
                              input=input_text, capture_output=True, text=True)

    def generate(self, *args, container=False, input_text=None):
        script = "generate_singularity_jobs.py" if container else "generate_jobs.py"
        command = [sys.executable, self.package / script, "-par",
                   self.parameters, "-w", self.work]
        if container:
            command += ["-singularity", self.image]
        return self.run_command(command + list(args), input_text)

    def assert_exit(self, result, status):
        self.assertEqual(result.returncode, status, result.stdout + result.stderr)

    def test_native_publish_uses_effective_parameters_and_resolving_links(self):
        bayes = self.directory / "bayes point.txt"
        bayes.write_text("calculate_polarization 1\nanalyze_HBT 1\n")
        result = self.generate("-n", "2", "-n_hydro", "2", "-id", "5", "-b",
                               bayes, "-seed", "0")
        self.assert_exit(result, 0)
        self.assertIn("----------> * <----------   ⚛️  iEBE-MUSIC 🎵", result.stdout)
        self.assertIn("Git commit unavailable", result.stdout)
        self.assertIn(f"Staging input parameter files for {self.work}...",
                      result.stdout)
        self.assertNotIn(".job folder-", result.stdout)
        self.assertIn(f"Generated 2 jobs in {self.work}", result.stdout)
        self.assertEqual((self.work / "event_plan.tsv").read_text(),
                         "0\t5\t2\tself\n1\t7\t2\tself\n")
        job = self.work / "event_1"
        self.assertTrue((job / "MUSIC/MUSIChydro").resolve().is_file())
        self.assertTrue((job / "MUSIC/EOS/table.dat").resolve().is_file())
        self.assertTrue((job / "Trasport_ev_0/hadronic_afterburner_toolkit").is_dir())
        self.assertTrue((job / "run_spinPol.sh").is_file())
        ordinary = job / "Trasport_ev_0/iSS/iSS_parameters.dat"
        spin = job / "Trasport_ev_1/iSS/iSS_parameters.dat"
        self.assertIn("calculate_polarization = 0\n", ordinary.read_text())
        self.assertIn("afterburner_type = 1\n", ordinary.read_text())
        self.assertIn("run_urqmd_in_memory = 1\n", ordinary.read_text())
        self.assertIn("run_smash_in_memory = 0\n", ordinary.read_text())
        self.assertIn("use_binary_format = 1\n", ordinary.read_text())
        self.assertIn("randomSeed = 1\n", ordinary.read_text())
        self.assertIn("music_binary_surface_columns = 36\n", ordinary.read_text())
        self.assertIn("MC_sampling = 0\n", spin.read_text())
        self.assertIn("run_urqmd_in_memory = 0\n", spin.read_text())
        for directory in (job, job / "Trasport_ev_0"):
            analysis_settings = directory / "hadronic_afterburner_toolkit/parameters.dat"
            self.assertIn("read_in_mode = 9\n", analysis_settings.read_text())
        self.assertFalse((job / "Trasport_ev_0/osc2u").exists())
        self.assertFalse((job / "Trasport_ev_0/urqmd").exists())
        self.assert_exit(self.run_command(["bash", job / "submit_job.script"]), 0)
        argv = json.loads((job / "invocation.json").read_text())
        self.assertEqual(argv[2:4], ["2", "7"])
        self.assertEqual(argv[11], "True")

    def test_decay_and_gzip_settings_follow_effective_parameter_overrides(self):
        with self.parameters.open("a") as config:
            config.write("control_dict['afterburner_type'] = 'DeCaY'\n"
                         "iss_dict.update(afterburner_type=1, run_urqmd_in_memory=1, "
                         "use_binary_format=1, use_gzip_format=0)\n"
                         "hadronic_afterburner_toolkit_dict['read_in_mode'] = 21\n")
        bayes = self.directory / "gzip point.txt"
        bayes.write_text("use_binary_format 0\nuse_gzip_format 1\n")
        self.assert_exit(self.generate("-b", bayes), 0)
        job = self.work / "event_0"
        sampler = (job / "Trasport_ev_0/iSS/iSS_parameters.dat").read_text()
        for setting in ("afterburner_type = 0", "run_urqmd_in_memory = 0",
                        "perform_decays = 1", "use_binary_format = 0.0",
                        "use_gzip_format = 1.0"):
            self.assertIn(setting + "\n", sampler)
        analysis = (job / "hadronic_afterburner_toolkit/parameters.dat").read_text()
        self.assertIn("read_in_mode = 10\n", analysis)
        script = (job / "run_afterburner.sh").read_text()
        self.assertIn("samples=particle_samples.gz\n", script)
        self.assertIn("particles=particle_samples.gz\n", script)

    def test_event_averaged_source_follows_music_string_settings(self):
        with self.parameters.open("a") as config:
            config.write("music_dict = {'Initial_profile': 132, "
                         "'string_source_sigma_x': 0.4, "
                         "'string_baryon_rest_mass': 0.3}\n"
                         "mcglauber_dict = {'averaged_source_nev': 25}\n")
        bayes = self.directory/"design point.txt"
        bayes.write_text("string_source_sigma_x 0.6\n")
        self.assert_exit(self.generate("-b", bayes), 0)
        job = self.work/"event_0"
        glauber = dict(
            line.split(None, 1)
            for line in (job/"3dMCGlauber/input").read_text().splitlines())
        self.assertEqual(glauber["event_averaged_source"], "1")
        self.assertEqual(glauber["averaged_source_nev"], "25")
        # The parameter file changes MUSIC's setting, and the source follows.
        self.assertEqual(glauber["string_source_sigma_x"], "0.6")
        self.assertEqual(glauber["baryon_rest_mass"], "0.3")
        self.assertEqual(glauber["string_source_sigma_eta"], "0.5")
        music = (job/"MUSIC/music_input_mode_2").read_text()
        self.assertIn(
            "Initial_Distribution_input_filename  "
            "initial/event_averaged_source.dat\n", music)
        self.assertNotIn("--centrality_bins",
                         (job/"submit_job.script").read_text())

        parameters = self.directory/"bins.py"
        parameters.write_text(
            self.parameters.read_text()
            + "control_dict['averaged_source_centrality_bins'] = "
            "[[0, 2.5], (2.5, 40), [0, 5]]\n")
        self.assert_exit(
            self.run_command([
                sys.executable, self.package/"generate_jobs.py", "-par",
                parameters, "-w", self.directory/"bins"
            ]), 0)
        self.assertIn(
            " --centrality_bins=0:2.5,2.5:40,0:5\n",
            (self.directory/"bins/event_0/submit_job.script").read_text())

        # cenMin >= cenMax names the bad bin
        bins = "control_dict['averaged_source_centrality_bins'] = "
        for bad in ("[40, 0]", "[5, 5]"):
            parameters.write_text(self.parameters.read_text() + bins
                                  + f"[[0, 20], {bad}]\n")
            shutil.rmtree(self.work, ignore_errors=True)
            result = self.run_command([
                sys.executable, self.package/"generate_jobs.py", "-par",
                parameters, "-w", self.work
            ])
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(f"a bin is {bad}", result.stdout + result.stderr)
            self.assertFalse(self.work.exists())

        for extra in (bins + "[]\n", bins + "[0, 10]\n", bins + "[[10]]\n",
                      bins + "[[0, 10, 20]]\n", bins + "[[0, 110]]\n",
                      bins + "[[-5, 10]]\n", bins + "['01']\n",
                      bins + "'0:10'\n",
                      "control_dict['averaged_source_centrality_edges'] = "
                      "[0, 10]\n",
                      bins + "[[0, 10]]\n"
                      "mcglauber_dict['database_name'] = 'fixCentrality'\n",
                      bins + "[[0, 10]]\n"
                      "music_dict['Initial_profile'] = 13\n",
                      "mcglauber_dict['baryon_rest_mass'] = 0.1\n",
                      "mcglauber_dict['database_name'] = 'db.h5'\n",
                      "mcglauber_dict['averaged_source_nev'] = 0\n"):
            parameters = self.directory/"conflict.py"
            parameters.write_text(self.parameters.read_text() + extra)
            shutil.rmtree(self.work, ignore_errors=True)
            result = self.run_command([
                sys.executable, self.package/"generate_jobs.py", "-par",
                parameters, "-w", self.work
            ])
            self.assertNotEqual(result.returncode, 0, extra)
            self.assertFalse(self.work.exists(), extra)

        parameters = self.directory/"single events.py"
        parameters.write_text(
            "control_dict = {'initial_state_type': '3DMCGlauber_dynamical'}\n"
            "mcglauber_dict = {'event_averaged_source': 1}\n")
        result = self.run_command([
            sys.executable, self.package/"generate_jobs.py", "-par", parameters,
            "-w", self.directory/"single"
        ])
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Initial_profile 132", result.stdout + result.stderr)

    def test_smash_forces_binary_transport_and_keeps_spin_sampling_disabled(self):
        with self.parameters.open("a") as config:
            config.write("control_dict['afterburner_type'] = 'SMASH'\n"
                         "iss_dict.update(afterburner_type=1, run_urqmd_in_memory=1, "
                         "run_smash_in_memory=0, run_jam_in_memory=1, use_binary_format=0, "
                         "use_gzip_format=1, use_OSCAR_format=1, use_UrQMD_format=1, "
                         "calculate_polarization=1)\n"
                         "hadronic_afterburner_toolkit_dict['read_in_mode'] = 10\n")
        self.assert_exit(self.generate("-seed", "0"), 0)
        job = self.work / "event_0"
        sampler = (job / "Trasport_ev_0/iSS/iSS_parameters.dat").read_text()
        for setting in ("afterburner_type = 2", "run_urqmd_in_memory = 0",
                        "run_smash_in_memory = 1", "run_jam_in_memory = 0",
                        "perform_decays = 0",
                        "use_binary_format = 1", "use_gzip_format = 0",
                        "use_OSCAR_format = 0", "use_UrQMD_format = 0",
                        "randomSeed = 1"):
            self.assertIn(setting + "\n", sampler)
        spin = (job / "Trasport_ev_1/iSS/iSS_parameters.dat").read_text()
        self.assertIn("MC_sampling = 0\n", spin)
        self.assertIn("run_urqmd_in_memory = 0\n", spin)
        self.assertIn("run_smash_in_memory = 0\n", spin)
        analysis = (job / "hadronic_afterburner_toolkit/parameters.dat").read_text()
        self.assertIn("read_in_mode = 9\n", analysis)
        self.assertIn("EOS_to_use  91\n", (job / "MUSIC/music_input_mode_2").read_text())
        self.assert_exit(self.run_command(["bash", job / "submit_job.script"]), 0)
        self.assertEqual(json.loads((job / "invocation.json").read_text())[-2], "smash")

        self.work = self.directory / "container job"
        self.assert_exit(self.generate(container=True), 0)

    def test_jam_selects_transport_and_keeps_eos_regulation(self):
        with self.parameters.open("a") as config:
            config.write("control_dict['afterburner_type'] = 'JaM'\n"
                         "music_dict = {'EOS_to_use': 9}\n"
                         "iss_dict.update(afterburner_type=2, regulateEOS=1, "
                         "run_urqmd_in_memory=1, run_smash_in_memory=1, "
                         "run_jam_in_memory=0, calculate_polarization=1, "
                         "use_binary_format=0, use_gzip_format=1, jam_duration=70)\n"
                         "hadronic_afterburner_toolkit_dict['analyze_HBT'] = 1\n")
        self.assert_exit(self.generate("-seed", "0"), 0)
        job = self.work / "event_0"
        sampler = (job / "Trasport_ev_0/iSS/iSS_parameters.dat").read_text()
        # iSS has JAM HRG tables since 2e8fa7e, so regulateEOS is kept.
        for setting in ("afterburner_type = 3", "regulateEOS = 1",
                        "run_urqmd_in_memory = 0", "run_smash_in_memory = 0",
                        "run_jam_in_memory = 1", "perform_decays = 0",
                        "jam_duration = 70", "jam_max_step = 8000",
                        "jam_seed = -1", "randomSeed = 1"):
            self.assertIn(setting + "\n", sampler)
        spin = (job / "Trasport_ev_1/iSS/iSS_parameters.dat").read_text()
        self.assertIn("MC_sampling = 0\n", spin)
        self.assertIn("run_jam_in_memory = 0\n", spin)
        analysis = (job / "hadronic_afterburner_toolkit/parameters.dat").read_text()
        self.assertIn("read_in_mode = 10\n", analysis)
        for folder in (job, job / "Trasport_ev_0"):
            table = folder / "hadronic_afterburner_toolkit/EOS/pdg.dat"
            self.assertEqual(table.resolve(),
                             (self.work / "codes/iSS_code/iSS_tables/pdg-JAM.dat").resolve())
            self.assertTrue(table.is_file())
        self.assertIn("EOS_to_use  9\n", (job / "MUSIC/music_input_mode_2").read_text())
        self.assert_exit(self.run_command(["bash", job / "submit_job.script"]), 0)
        self.assertEqual(json.loads((job / "invocation.json").read_text())[-2], "jam")

    def test_smash_warns_and_replaces_incompatible_music_eos(self):
        with self.parameters.open("a") as config:
            config.write("control_dict['afterburner_type'] = 'SMASH'\n"
                         "music_dict = {'EOS_to_use': 9}\n")
        for container in (False, True):
            with self.subTest(container=container):
                self.work = self.directory / ("container job" if container
                                              else "native job")
                result = self.generate(container=container)
                self.assert_exit(result, 0)
                self.assertIn("EOS_to_use = 9 is incompatible with SMASH",
                              result.stderr)
                self.assertIn("Switching to EOS_to_use = 91", result.stderr)
                if not container:
                    hydro = self.work / "event_0/MUSIC/music_input_mode_2"
                    self.assertIn("EOS_to_use  91\n", hydro.read_text())
        with self.parameters.open("a") as config:
            config.write("music_dict['EOS_to_use'] = 14\n")
        self.work = self.directory / "compatible eos job"
        result = self.generate()
        self.assert_exit(result, 0)
        self.assertNotIn("EOS_to_use", result.stderr)
        hydro = self.work / "event_0/MUSIC/music_input_mode_2"
        self.assertIn("EOS_to_use  14\n", hydro.read_text())

    def test_microcanonical_sampling_uses_fixed_repetitions(self):
        original = self.parameters.read_text()
        for mode, target, container in ((5, 1, False), (5, 1, True),
                                        (5, 0, False), (4, 1, False)):
            with self.subTest(mode=mode, target=target, container=container):
                self.work = self.directory / f"job-{mode}-{target}-{container}"
                self.parameters = self.work.with_suffix(".py")
                self.parameters.write_text(
                    original + f"iss_dict.update(MC_sampling={mode}, "
                    f"sample_upto_desired_particle_number={target}, "
                    "number_of_repeated_sampling=23)\n")
                result = self.generate(container=container)
                self.assert_exit(result, 0)
                warning = ("Microcanonical sampling does not yet support "
                           "sample_upto_desired_particle_number = 1")
                if mode == 5 and target == 1:
                    self.assertIn(warning, result.stderr)
                    self.assertIn("number_of_repeated_sampling = 23",
                                  result.stderr)
                else:
                    self.assertNotIn(warning, result.stderr)
                if not container:
                    sampler = (self.work / "event_0/Trasport_ev_0/iSS/"
                               "iSS_parameters.dat").read_text()
                    self.assertIn(f"MC_sampling = {mode}\n", sampler)
                    expected_target = 0 if mode == 5 else target
                    self.assertIn("sample_upto_desired_particle_number = "
                                  f"{expected_target}\n", sampler)
                    self.assertIn("number_of_repeated_sampling = 23\n",
                                  sampler)

    def test_invalid_output_formats_publish_no_jobs(self):
        original = self.parameters.read_text()
        settings = (("use_gzip_format=1", "Multiple iSS output formats"),
                    ("use_OSCAR_format=1", "Multiple iSS output formats"),
                    ("use_UrQMD_format=1", "Multiple iSS output formats"),
                    ("use_binary_format=0", "Enable exactly one supported"),
                    ("use_binary_format=0, use_OSCAR_format=1",
                     "Enable exactly one supported"))
        for options, diagnostic in settings:
            self.parameters.write_text(original + f"iss_dict.update({options})\n")
            for container in (False, True):
                with self.subTest(options=options, container=container):
                    result = self.generate(container=container)
                    self.assert_exit(result, 2)
                    self.assertIn(diagnostic, result.stderr)
                    self.assertFalse(self.work.exists())

    def test_photons_are_computed_by_music(self):
        original = self.parameters.read_text()
        self.parameters.write_text(
            original.replace(
                "'walltime': '04:12:00'", "'walltime': '04:12:00', "
                "'compute_photon_emission': True")
            + "photon_dict = {'norder': 6, 'T_sw_low': 0.17, 'alpha_s': 0.3,"
            " 'delta_y_max': 2.5}\n"
            "music_dict = {'EM_Rate_T_sw_high': 0.18}\n")
        # MUSIC built without photon emission has no rate tables.
        result = self.generate()
        self.assert_exit(result, 2)
        self.assertIn("needs MUSIC built with photon emission", result.stderr)
        self.assertFalse(self.work.exists())
        self.write(self.package/"codes/MUSIC_code/ph_rates/rate.dat", "")
        self.assert_exit(self.generate(), 0)
        job = self.work/"event_0"
        music = (job/"MUSIC/music_input_mode_2").read_text().splitlines()
        for setting in (
                "turn_on_EM_emission  1", "EM_vnOrder  6", "EM_nphi  24",
                "EM_np  12", "EMRate_alphaS  0.3", "EM_turn_on_dilepton  1",
                "EM_dilepton_rate_order  1", "EM_Rate_T_sw  0.17",
                "EM_Rate_T_sw_high  0.18", "output_evolution_data  0",
                "EM_delta_y_max  2.5",
                "emission_parameter_file  photonParameters.input"):
            self.assertIn(setting, music)
        self.assertTrue((job/"MUSIC/ph_rates/rate.dat").resolve().is_file())
        photon = (job/"MUSIC/photonParameters.input").read_text()
        self.assertIn("norder = 6\n", photon)
        self.assertIn("delta_y_max = 2.5\n", photon)
        self.assertFalse((job/"run_photon.sh").exists())
        self.assertFalse((job/"photonEmission_hydroInterface").exists())
        self.assertIn("collect_emission", (job/"run_hydro.sh").read_text())
        # turn_on_EM_emission alone also requests the photons.
        shutil.rmtree(self.work)
        self.parameters.write_text(
            original + "music_dict = {'turn_on_EM_emission': 1}\n")
        self.assert_exit(self.generate(), 0)
        script = (self.work/"event_0/submit_job.script").read_text()
        # compute_polarization, then compute_photon_emission
        self.assertIn('"$seed_add" False True ', script)
        # EM_norder, the name before MUSIC 355d0b1, sets EM_vnOrder.
        shutil.rmtree(self.work)
        self.parameters.write_text(
            original + "music_dict = {'turn_on_EM_emission': 1, "
            "'EM_norder': 3}\n")
        result = self.generate()
        self.assert_exit(result, 0)
        self.assertIn("EM_norder is now EM_vnOrder", result.stderr)
        music = (self.work/"event_0/MUSIC/music_input_mode_2").read_text()
        self.assertIn("EM_vnOrder  3\n", music)
        self.assertNotIn("EM_norder", music)
        # MUSIC needs EM_nphi >= 2*EM_vnOrder - 1.
        shutil.rmtree(self.work)
        self.parameters.write_text(
            original + "music_dict = {'turn_on_EM_emission': 1}\n"
            "photon_dict = {'norder': 13}\n")
        result = self.generate()
        self.assert_exit(result, 2)
        self.assertIn("EM_nphi = 24 cannot resolve EM_vnOrder = 13",
                      result.stderr)
        self.assertFalse(self.work.exists())

    def test_failed_replacement_keeps_existing_campaign(self):
        self.work.mkdir()
        (self.work / "original").write_text("keep")
        (self.package / "codes/MUSIC_code/MUSIChydro").unlink()
        result = self.generate(input_text="yes\n")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Missing runtime file", result.stderr)
        self.assertEqual(list(self.work.iterdir()), [self.work / "original"])
        self.assertEqual(list(self.directory.glob(".job folder-*")), [])

    def test_native_continue_requires_complete_job_layout(self):
        self.work.mkdir()
        self.write(self.work / "event_0/submit_job.script", "")
        result = self.generate("--continueFlag")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Incomplete job directory", result.stderr)

    def test_transport_worker_flag_and_legacy_campaign_reuse(self):
        self.assert_exit(self.generate("-n_transport", "2"), 0)
        job = self.work / "event_0"
        self.assertTrue((job / "Trasport_ev_1/iSS/iSS_parameters.dat").is_file())
        self.assertFalse((job / "UrQMDev_0").exists())
        self.assert_exit(self.run_command(["bash", job / "submit_job.script"]), 0)
        argv = json.loads((job / "invocation.json").read_text())
        self.assertEqual(argv[4:6], ["2", "2"])
        self.assert_exit(self.generate("--continueFlag", "--n_transport_per_hydro",
                                       "2"), 0)

        metadata = self.work / ".job_inputs.json"
        old_metadata = metadata.read_text().replace("n_transport_per_hydro",
                                                    "n_urqmd_per_hydro")
        metadata.write_text(old_metadata)
        for worker in range(2):
            (job / f"Trasport_ev_{worker}").rename(job / f"UrQMDev_{worker}")
        # campaigns generated before the driver was renamed
        (job / "hydro_plus_transport_driver.py").rename(
            job / "hydro_plus_UrQMD_driver.py")
        reused = self.generate("--continueFlag", "-n_urqmd", "2")
        self.assert_exit(reused, 0)
        self.assertIn("Reusing generated jobs", reused.stdout)
        self.assertEqual(metadata.read_text(), old_metadata)
        self.assertTrue((job / "UrQMDev_1/iSS/iSS_parameters.dat").is_file())
        mismatch = self.generate("--continueFlag", "-n_transport", "1")
        self.assert_exit(mismatch, 2)
        self.assertIn("Job inputs differ", mismatch.stderr)

    def test_native_pipeline_budgets_threads_and_passes_the_driver_flag(self):
        bayes = self.directory/"bayes point.txt"
        bayes.write_text("calculate_polarization 1\n")
        options = ("-n_th", "4", "-n_transport", "4", "--pipeline_hydro",
                   "--hydro_threads", "2", "-b", bayes)
        result = self.generate(*options)
        self.assert_exit(result, 0)
        self.assertIn(
            "Increasing thread count to 6 to match transport workers "
            "and hydro threads", result.stdout)
        job = self.work/"event_0"
        # The look-ahead stages get the hydro threads; spin runs beside them.
        self.assertIn("export OMP_NUM_THREADS=2\n",
                      (job/"run_hydro.sh").read_text())
        self.assertIn("export OMP_NUM_THREADS=4\n",
                      (job/"run_spinPol.sh").read_text())
        self.assert_exit(self.run_command(["bash", job/"submit_job.script"]), 0)
        argv = json.loads((job/"invocation.json").read_text())
        self.assertEqual(argv[4:6], ["4", "6"])
        self.assertEqual(argv[-1], "--pipeline_hydro")
        recorded = json.loads((self.work/".job_inputs.json").read_text())
        self.assertEqual((recorded["options"]["pipeline_hydro"],
                          recorded["options"]["hydro_threads"]), (True, 2))
        self.assert_exit(self.generate(*options, "--continueFlag"), 0)
        mismatch = self.generate("-n_th", "4", "-n_transport", "4", "-b", bayes,
                                 "--continueFlag")
        self.assert_exit(mismatch, 2)
        self.assertIn("Job inputs differ", mismatch.stderr)

        # Sequential campaigns keep the earlier metadata and driver arguments.
        self.work = self.directory/"sequential"
        self.assert_exit(self.generate("-n_th", "4", "-n_transport", "4"), 0)
        recorded = json.loads((self.work/".job_inputs.json").read_text())
        self.assertNotIn("pipeline_hydro", recorded["options"])
        job = self.work/"event_0"
        self.assertIn("export OMP_NUM_THREADS=4\n",
                      (job/"run_hydro.sh").read_text())
        self.assert_exit(self.run_command(["bash", job/"submit_job.script"]), 0)
        self.assertNotIn("--pipeline_hydro",
                         json.loads((job/"invocation.json").read_text()))

    def run_launcher(self,
                     launcher,
                     arguments,
                     supports_pipeline,
                     environment=None):
        """Run a container launcher with a stand-in for the image's generator."""
        generator = self.directory/"image generator.py"
        options = "--n_transport_per_hydro"
        if supports_pipeline:
            options += " --pipeline_hydro --hydro_threads"
        self.write(
            generator, f"""#!/usr/bin/env python3
import json, sys
if sys.argv[1:] == ["--help"]:
    print("{options}")
else:
    with open("generator-arguments.json", "w") as record:
        json.dump(sys.argv[1:], record)
""")
        generator.chmod(0o700)
        copy = self.directory/"launcher.sh"
        copy.write_text(launcher.read_text().replace(
            "/opt/iEBE-MUSIC/generate_jobs.py", quote(str(generator))))
        run = self.directory/"run"
        shutil.rmtree(run, ignore_errors=True)
        for folder in ("work/event_0", "playground/event_0"):
            self.write(run/folder/"submit_job.script", "exit 0\n")
        # The OSG launcher collects the results after a successful run.
        self.write(run/"collect_job_results.py", "")
        result = subprocess.run(["bash", copy, *arguments],
                                cwd=run,
                                env={
                                    **self.environment,
                                    **(environment or {})
                                },
                                capture_output=True,
                                text=True)
        self.assert_exit(result, 0)
        return (json.loads(
            (run/"generator-arguments.json").read_text()), result.stderr)

    @staticmethod
    def option(arguments, name):
        return arguments[arguments.index(name) + 1]

    def test_container_pipeline_reaches_the_image_generator(self):
        self.assert_exit(
            self.generate("-c",
                          "wsugrid",
                          "--gpu",
                          "-n_th",
                          "6",
                          "--pipeline_hydro",
                          "--hydro_threads",
                          "2",
                          container=True), 0)
        submit = (self.work/"event_0/submit_job.script").read_text()
        self.assertIn("export IEBE_HYDRO_THREADS=2\n", submit)
        launch, = [
            line for line in submit.splitlines()
            if "./run_singularity.sh" in line
        ]
        # ... first_event n_hydro n_transport n_threads seed || status=$?
        self.assertEqual(
            launch.split("||")[0].split()[-5:-1], ["0", "1", "4", "6"])
        sequential = self.directory/"sequential"
        self.work, pipelined = sequential, self.work
        self.assert_exit(
            self.generate("-c",
                          "wsugrid",
                          "--gpu",
                          "-n_th",
                          "6",
                          container=True), 0)
        self.assertNotIn("IEBE_HYDRO_THREADS",
                         (sequential/"event_0/submit_job.script").read_text())

        for name in ("WSUgrid/run_singularity.sh", "Roihu/run_apptainer.sh"):
            launcher = self.package/"Cluster_supports"/name
            arguments = ["work", self.parameters.name, "0", "2", "4", "6", "17"]
            with self.subTest(launcher=name):
                argv, _ = self.run_launcher(launcher, arguments, True,
                                            {"IEBE_HYDRO_THREADS": "2"})
                self.assertEqual(self.option(argv, "-n_transport"), "4")
                self.assertEqual(self.option(argv, "--hydro_threads"), "2")
                self.assertIn("--pipeline_hydro", argv)
                # Older images run the events in sequence with all threads.
                argv, warning = self.run_launcher(launcher, arguments, False,
                                                  {"IEBE_HYDRO_THREADS": "2"})
                self.assertEqual(self.option(argv, "-n_transport"), "6")
                self.assertNotIn("--pipeline_hydro", argv)
                self.assertIn("cannot overlap hydro with transport", warning)
                argv, _ = self.run_launcher(launcher, arguments, True)
                self.assertEqual(self.option(argv, "-n_transport"), "4")
                self.assertNotIn("--pipeline_hydro", argv)

        self.work = self.directory/"osg pipeline"
        self.assert_exit(
            self.generate("-c",
                          "osg",
                          "--gpu",
                          "-n_th",
                          "4",
                          "--pipeline_hydro",
                          "-seed",
                          "3",
                          "-singularity",
                          "/ospool/ap40/data/x/i.sif",
                          container=True), 0)
        launcher = self.work/"run_singularity.sh"
        arguments = [self.parameters.name, "0", "2", "4", "3"]
        argv, _ = self.run_launcher(launcher, arguments, True)
        self.assertEqual(self.option(argv, "-n_transport"), "3")
        self.assertEqual(self.option(argv, "-n_th"), "4")
        self.assertEqual(self.option(argv, "--hydro_threads"), "1")
        argv, _ = self.run_launcher(launcher, arguments, False)
        self.assertEqual(self.option(argv, "-n_transport"), "4")
        self.assertNotIn("--pipeline_hydro", argv)

    def test_pipeline_needs_threads_left_for_transport(self):
        result = self.generate("-c",
                               "wsugrid",
                               "--gpu",
                               "-n_th",
                               "2",
                               "--pipeline_hydro",
                               "--hydro_threads",
                               "2",
                               container=True)
        self.assert_exit(result, 2)
        self.assertIn("more --n_threads than --hydro_threads", result.stderr)
        self.assertFalse(self.work.exists())
        result = self.run_command([
            sys.executable,
            self.package/"Cluster_supports/OSG/generate_submission_script.py",
            "--gpu", "--pipeline_hydro", "-nth", "1", "-param", self.parameters,
            "-singularity", "/ospool/ap40/data/x/i.sif", "-w", self.work
        ])
        self.assert_exit(result, 2)
        self.assertIn("more --n_threads than --hydro_threads", result.stderr)
        result = self.generate("--pipeline_hydro", "--hydro_threads", "0")
        self.assert_exit(result, 2)
        self.assertIn("--hydro_threads must be positive", result.stderr)

    def test_native_continue_rejects_mismatched_arguments_or_parameters(self):
        self.assert_exit(self.generate(), 0)
        self.assert_exit(self.generate("--continueFlag"), 0)
        result = self.generate("--continueFlag", "-seed", "71")
        self.assert_exit(result, 2)
        self.assertIn("Job inputs differ", result.stderr)
        with self.parameters.open("a") as config:
            config.write("iss_dict['calculate_polarization'] = 1\n")
        result = self.generate("--continueFlag")
        self.assert_exit(result, 2)
        self.assertIn("Job inputs differ", result.stderr)
        self.assertFalse((self.work / "event_0/run_spinPol.sh").exists())

    def test_invalid_counts_and_clusters_publish_no_jobs(self):
        for container in (False, True):
            for args in (("-n", "0"), ("-c", "unlisted"), ("-id", "-1")):
                with self.subTest(container=container, args=args):
                    self.assert_exit(self.generate(*args, container=container), 2)
                    self.assertFalse(self.work.exists())
        with self.parameters.open("a") as config:
            config.write("control_dict['afterburner_nIter'] = 0\n")
        for container in (False, True):
            with self.subTest(container=container):
                result = self.generate(container=container)
                self.assert_exit(result, 2)
                self.assertIn("afterburner_nIter must be a positive integer",
                              result.stderr)
                self.assertFalse(self.work.exists())

    def test_smooth_initial_conditions_validate_requested_range_and_pairs(self):
        self.parameters.write_text(
            "control_dict = {'initial_state_type': '3DMCGlauber_consttau'}\n"
            "mcglauber_dict = {'database_name': 'thickness inputs'}\n")
        ta = self.directory / "thickness inputs/nuclear_thickness_TA_00.dat"
        self.write(ta, "1\n")
        result = self.generate()
        self.assertIn("Missing thickness input", result.stderr)
        self.assertFalse(self.work.exists())
        self.write(ta.with_name("nuclear_thickness_TB_00.dat"), "1\n")
        result = self.generate("-n_hydro", "2")
        self.assertIn("but found 1 TA files", result.stderr)
        self.assertFalse(self.work.exists())

    def test_container_runtime_arguments_and_collection_retry(self):
        launcher = self.directory / "run fixture.py"
        launcher.write_text("""#!/usr/bin/env python3
import json
from pathlib import Path
import sys
import h5py
work, params, start, count, *rest = sys.argv[1:]
Path("container-arguments.json").write_text(json.dumps(sys.argv[1:]))
if Path("fail-launch").exists():
    sys.exit(19)
for event in range(int(start), int(start) + int(count)):
    folder = Path(work, "event_0", f"EVENT_RESULTS_{event}")
    folder.mkdir(parents=True, exist_ok=True)
    if event == int(start) + 1 and Path("partial").exists():
        continue
    group = f"spvn_results_{event}"
    with h5py.File(folder / f"{group}.h5", "w") as archive:
        archive.create_group(group).create_dataset("value", data=event)
    suffix = "bin" if event == int(start) else "gz"
    (folder / f"particle_list_{event}.{suffix}").write_bytes(b"particle list")
""")
        bayes = self.directory / "design point.txt"
        bayes.write_text("analyze_HBT 0\n")
        self.assert_exit(self.generate("-n_hydro", "2", "-id", "7", "-exe",
                                       launcher, "-b", bayes, container=True), 0)
        job = self.work / "event_0"
        script = job / "submit_job.script"
        result = job / "RESULTS_0.h5"
        (job / "unrelated.h5").touch()
        (job / "fail-launch").touch()
        self.assert_exit(self.run_command(["bash", script]), 19)
        self.assertFalse(result.exists())
        (job / "fail-launch").unlink()

        (job / "partial").touch()
        self.assert_exit(self.run_command(["bash", script]), 1)
        self.assertFalse(result.exists())
        work, = job.glob("playground_job folder_*_0")
        raw = work / "event_0/EVENT_RESULTS_7/spvn_results_7.h5"
        self.assertTrue(raw.is_file())

        (job / "partial").unlink()
        self.assert_exit(self.run_command(["bash", script]), 0)
        argv = json.loads((job / "container-arguments.json").read_text())
        self.assertEqual(argv[1:4], [self.parameters.name, "7", "2"])
        self.assertEqual(argv[-1], bayes.name)
        with h5py.File(result, "r") as archive:
            self.assertEqual(set(archive), {"spvn_results_7", "spvn_results_8"})
        diagnostics = job / "temp" / work.name / "URQMD_RESULTS"
        self.assertTrue((diagnostics / "particle_list_7.bin").is_file())
        self.assertTrue((diagnostics / "particle_list_8.gz").is_file())
        (job / "fail-launch").touch()
        self.assert_exit(self.run_command(["bash", script]), 0)

    def test_node_local_work_is_private_to_a_campaign_and_removed(self):
        launcher = self.directory / "run fixture.py"
        launcher.write_text("""#!/usr/bin/env python3
from pathlib import Path
import sys
import h5py
folder = Path(sys.argv[1], "event_0", "EVENT_RESULTS_0")
folder.mkdir(parents=True, exist_ok=True)
if not Path("partial").exists():
    with h5py.File(folder / "spvn_results_0.h5", "w") as archive:
        archive.create_group("spvn_results_0").create_dataset("value", data=1)
""")
        original = self.parameters.read_text()
        for keep in (False, True):
            self.parameters.write_text(
                original + f"control_dict['save_kompost_results'] = {keep}\n")
            paths = []
            for parent in ("a", "b", "b"):
                self.work = self.directory / parent / "campaign"
                self.work.parent.mkdir(exist_ok=True)
                self.assert_exit(self.generate("-c", "wsugrid", "-exe", launcher,
                                               container=True,
                                               input_text="y\n"), 0)
                script = (self.work / "event_0/submit_job.script").read_text()
                paths.append(Path(next(line for line in script.splitlines()
                                       if line.startswith("work="))[5:]))
            self.assertEqual(len(set(paths)), 3)
            self.addCleanup(shutil.rmtree, paths[-1], True)
            (self.work / "event_0/partial").touch()
            command = ["bash", self.work / "event_0/submit_job.script"]
            self.assert_exit(self.run_command(command), 1)
            self.assertTrue(paths[-1].is_dir())
            (self.work / "event_0/partial").unlink()
            self.assert_exit(self.run_command(command), 0)
            self.assertTrue((self.work / "event_0/RESULTS_0.h5").is_file())
            self.assertEqual(paths[-1].is_dir(), keep)

    def collection_tools(self, *scripts):
        for name in (*scripts, "combine_multiple_hdf5.py"):
            shutil.copy2(ROOT / "utilities" / name, self.directory)
        # Stand-ins for h5copy and for the GNU ls option.
        for name, content in (
                ("ls", "#!/bin/bash\n"
                 '[ "$1" = --color=none ] && shift\nexec /bin/ls "$@"\n'),
                ("h5copy", "#!" + sys.executable + "\n"
                 "import sys, h5py\n"
                 "o = dict(zip(sys.argv[1::2], sys.argv[2::2]))\n"
                 "with h5py.File(o['-i']) as i, h5py.File(o['-o'], 'a') as f:\n"
                 "    i.copy(o['-s'], f, o['-d'])\n")):
            self.write(self.bin / name, content)
            (self.bin / name).chmod(0o700)
        self.environment["PATH"] = (str(self.bin) + os.pathsep
                                    + str(Path(sys.executable).parent)
                                    + os.pathsep + self.environment["PATH"])

    def test_finished_events_of_a_failed_job_are_saved_and_collected(self):
        launcher = self.directory / "run fixture.py"
        launcher.write_text("""#!/usr/bin/env python3
from pathlib import Path
import sys
import h5py
Path("launched").touch()
work = Path(sys.argv[1])
good = set(Path("good").read_text().split())
for event in range(3):
    folder = work / "event_0" / f"EVENT_RESULTS_{event}"
    folder.mkdir(parents=True, exist_ok=True)
    group = f"spvn_results_{event}"
    filename = folder / f"{group}.h5"
    (folder / f"particle_list_{event}.bin").write_bytes(b"particles")
    filename.unlink(missing_ok=True)
    if str(event) in good:
        with h5py.File(filename, "w") as archive:
            archive.create_group(group).create_dataset("value", data=event)
    elif event == 2:
        filename.write_text("truncated")
(work / "event_plan.tsv").write_text("0\\t0\\t3\\tself\\n")
sys.exit(0 if len(good) == 3 else 73)
""")
        self.assert_exit(self.generate("-n", "2", "-n_hydro", "3", "-exe",
                                       launcher, container=True), 0)
        self.collection_tools("collect_events_singularity.sh")
        jobs = [self.work / f"event_{job}" for job in range(2)]
        # job 1 covers events 3 to 5; only its launcher status matters here
        (jobs[1] / "good").write_text("")
        self.assert_exit(self.run_command(["bash", jobs[1] / "submit_job.script"]), 73)
        self.assertFalse((jobs[1] / "PARTIAL_RESULTS_1.h5").exists())

        job = jobs[0]
        command = ["bash", job / "submit_job.script"]
        partial, result = job / "PARTIAL_RESULTS_0.h5", job / "RESULTS_0.h5"

        def run(good, status):
            (job / "good").write_text(good)
            completed = self.run_command(command)
            self.assert_exit(completed, status)
            return completed.stdout

        def groups(filename):
            with h5py.File(filename) as archive:
                return sorted(archive)

        self.assertIn("Collected 2 of 3 events", run("0 1", 73))
        self.assertFalse(result.exists())
        self.assertEqual(groups(partial), ["spvn_results_0", "spvn_results_1"])
        particles, = job.glob("temp/*/URQMD_RESULTS")
        self.assertEqual({f.name for f in particles.iterdir()},
                         {"particle_list_0.bin", "particle_list_1.bin"})
        # A retry with fewer finished events keeps the earlier set.
        self.assertIn("Keeping", run("1", 73))
        self.assertEqual(groups(partial), ["spvn_results_0", "spvn_results_1"])

        collect = ["bash", "./collect_events_singularity.sh", self.work.name, "out"]
        # The collector does not quote its folders.
        renamed = self.directory / "run"
        self.work.rename(renamed)
        self.work = renamed
        collect[2] = "run"
        job = renamed / "event_0"
        partial, result = job / "PARTIAL_RESULTS_0.h5", job / "RESULTS_0.h5"
        command = ["bash", job / "submit_job.script"]
        self.assertIn("some events failed", self.run_command(collect).stdout)
        self.assertTrue(partial.is_file())
        completed = renamed.with_name("complete")
        shutil.copytree(renamed, completed)
        self.assert_exit(self.run_command(collect + ["--include-partial"]), 0)
        self.assertEqual(groups(self.directory / "out/run/run.h5"),
                         ["spvn_results_0", "spvn_results_1"])
        self.assertEqual(len(list((self.directory / "out/run/URQMD_RESULTS").iterdir())), 2)
        # Events that were collected must not be simulated again.
        (job / "launched").unlink()
        self.assertIn("already collected", run("0 1 2", 0))
        self.assertFalse((job / "launched").exists())

        job = completed / "event_0"
        command = ["bash", job / "submit_job.script"]
        run("0 1 2", 0)
        self.assertEqual(len(groups(job / "RESULTS_0.h5")), 3)
        self.assertFalse((job / "PARTIAL_RESULTS_0.h5").exists())

    def test_native_collection_keeps_results_until_they_are_combined(self):
        self.collection_tools("collect_events.sh")
        copy = (self.bin / "h5copy").read_text()
        self.write(self.bin / "h5copy", "#!/bin/bash\nexit 1\n")
        run = self.directory / "run"
        (run / "model_parameters").mkdir(parents=True)
        (run / "parameters_dict_test.py").touch()

        def add_result(job, value):
            event = run / f"event_{job}" / "EVENT_RESULTS_0"
            event.mkdir(parents=True, exist_ok=True)
            with h5py.File(event / "spvn_results_0.h5", "w") as archive:
                archive.create_group("spvn_results_0")["value"] = value
            (event / "particle_list_0.bin").write_text(str(value))

        def values():
            with h5py.File(self.directory / "out/run/run.h5") as archive:
                return sorted(int(archive[name]["value"][()]) for name in archive)

        # Minimum-bias jobs can reuse event IDs in different centrality bins.
        add_result(0, 1)
        add_result(1, 2)
        command = ["bash", "./collect_events.sh", "run", "out"]
        self.assert_exit(self.run_command(command), 1)
        kept = list((self.directory / "out/run/SPVN_RESULTS").glob("*.h5"))
        self.assertEqual(len(kept), 2)
        self.write(self.bin / "h5copy", copy)
        self.assert_exit(self.run_command(command), 0)
        self.assertEqual(values(), [1, 2])
        particles = (self.directory / "out/run/URQMD_RESULTS").iterdir()
        self.assertEqual(sorted(f.read_text() for f in particles), ["1", "2"])
        add_result(0, 3)
        self.assert_exit(self.run_command(command), 0)
        self.assertEqual(values(), [1, 2, 3])
        self.assert_exit(self.run_command(command), 0)
        self.assertEqual(values(), [1, 2, 3])

    def test_osg_seeds_are_fixed_at_submission(self):
        result = self.generate("-c", "osg", "-seed", "-1")
        self.assert_exit(result, 2)
        self.assertIn("nonnegative --random_seed", result.stderr)
        seeds = []
        for name in ("a", "b"):
            self.work = self.directory / name
            self.assert_exit(self.generate(
                "-c", "osg", "--gpu", "-singularity",
                "osdf:///ospool/example/iebe.sif", container=True), 0)
            submit = (self.work / "singularity.submit").read_text()
            arguments = next(line for line in submit.splitlines()
                             if line.startswith("arguments"))
            seeds.append(int(arguments.rstrip('"').split()[-1]))
        self.assertTrue(all(seed >= 0 for seed in seeds))
        self.assertNotEqual(*seeds)

    def test_cuda_container_jobs_bind_host_gpu_for_simulation(self):
        with self.parameters.open("a") as config:
            config.write("music_dict = {'gpu_backend': 3}\n")
        for cluster, runtime in (("wsugrid", "singularity exec"),
                                 ("roihu", "apptainer exec")):
            with self.subTest(cluster=cluster):
                self.work = self.directory / f"{cluster} cuda job"
                self.assert_exit(self.generate("-c", cluster, container=True), 0)
                job = self.work / "event_0"
                self.assertEqual((job/self.parameters.name).read_bytes(),
                                 self.parameters.read_bytes())
                lines = (job/"submit_job.script").read_text().splitlines()
                simulation, = [line for line in lines if line.startswith(runtime)
                               and "collect_job_results.py" not in line]
                self.assertIn(" --nv ", simulation)
                collectors = [line for line in lines if "collect_job_results.py" in line]
                self.assertTrue(collectors)
                self.assertTrue(all(" --nv " not in line for line in collectors))
                self.assert_exit(self.run_command(
                    ["bash", "-n", job / "submit_job.script"]), 0)

    def test_container_validates_parameters_and_required_inputs(self):
        self.image.unlink()
        self.assertIn("Container image not found",
                      self.generate(container=True).stderr)
        self.image.touch()
        self.parameters.write_text("control_dict = {'unknown': 42}\n")
        self.assertIn("unknown", self.generate(container=True).stderr)
        self.assertFalse(self.work.exists())

    def test_gpu_resources_and_container_runtime_for_slurm_sites(self):
        with self.parameters.open("a") as config:
            config.write("music_dict = {'gpu_backend': 2, 'gpu_float': 0}\n")
        bayes = self.directory/"bayes point.txt"
        bayes.write_text("gpu_backend 3\ngpu_float 0\nanalyze_HBT 0\n")
        self.assert_exit(
            self.generate("-c",
                          "wsugrid",
                          "--gpu",
                          "-n_th",
                          "6",
                          "-b",
                          bayes,
                          container=True), 0)
        submit = self.work/"event_0/submit_job.script"
        music = run_path(str(submit.parent/self.parameters.name))["music_dict"]
        self.assertEqual(music, {"gpu_backend": 2, "gpu_float": 1})
        self.assertEqual((submit.parent/bayes.name).read_text(),
                         "analyze_HBT 0\n")
        text = submit.read_text()
        for line in ("#SBATCH -q gpu", "#SBATCH --gres=gpu:1", "#SBATCH --ntasks=1",
                     "#SBATCH --cpus-per-task=6", "module load apptainer"):
            self.assertIn(line, text)
        self.assertNotIn("#SBATCH --exclude", text)
        self.assertNotIn("#SBATCH --constraint", text)
        self.assertIn("apptainer exec --nv", text)
        self.assert_exit(self.run_command(["bash", "-n", submit]), 0)
        sbatch = self.bin / "sbatch"
        self.write(sbatch, '#!/bin/bash\ntest "$*" = "submit_job.script" || exit 9\n'
                   'echo "Submitted batch job 123"\n')
        sbatch.chmod(0o700)
        self.assert_exit(self.run_command(["bash", self.directory / "submit_all_jobs.sh",
                                           self.work]), 0)
        self.assertEqual((self.work / "event_0/job_id").read_text(), "123\n")

        self.work = self.directory / "nersc gpu"
        self.assert_exit(self.generate("-c", "nersc", "--gpu", "-n", "5",
                                       "-n_th", "24", "--account", "project_g",
                                       "-singularity", "docker://example/iebe:cuda",
                                       container=True), 0)
        submit = self.work / "submit_MPI_jobs.script"
        text = submit.read_text()
        for line in ("#SBATCH -C gpu", "#SBATCH --module=gpu",
                     "#SBATCH --qos=regular",
                     "#SBATCH --gpus-per-task=1", "#SBATCH --nodes=2",
                     "#SBATCH --ntasks=5", "#SBATCH --ntasks-per-node=4",
                     "#SBATCH --image=docker:example/iebe:cuda",
                     "#SBATCH -A project_g"):
            self.assertIn(line, text)
        self.assertIn("shifter ./run_singularity.sh",
                      (self.work / "event_0/submit_job.script").read_text())
        self.assertNotIn("job_MPI_wrapper.py", text)
        self.assertIn("--gpus-per-task=1 --cpu-bind=threads", text)
        music = run_path(str(self.work/"event_0"
                             /self.parameters.name))["music_dict"]
        self.assertEqual(music, {"gpu_backend": 2, "gpu_float": 1})
        self.assert_exit(self.run_command(["bash", "-n", submit]), 0)

    def test_gpu_request_requires_supported_site(self):
        result = self.generate("-c", "local", "--gpu", container=True)
        self.assert_exit(result, 2)
        self.assertIn("--gpu is supported on wsugrid, nersc, and osg", result.stderr)
        self.assertFalse(self.work.exists())

    def test_perlmutter_gpu_qos_fits_shared_cpu_and_gpu_limits(self):
        result = self.generate("-c", "nersc", "--gpu", container=True)
        self.assert_exit(result, 2)
        self.assertIn("need a Shifter image reference", result.stderr)
        self.assertFalse(self.work.exists())
        for jobs, cpus, qos, expected in (("2", "32", None, "shared"),
                                          ("2", "33", None, "regular"),
                                          ("1", "8", "regular", "regular"),
                                          ("3", "8", "shared", None)):
            with self.subTest(jobs=jobs, cpus=cpus, qos=qos):
                self.work = self.directory/f"gpu-{jobs}-{cpus}-{qos}"
                options = ["--node_type", qos] if qos else []
                image = "example/iebe:cuda" if qos == "regular" else "docker:example/iebe:cuda"
                result = self.generate("-c",
                                       "nersc",
                                       "--gpu",
                                       "-n",
                                       jobs,
                                       "-n_th",
                                       cpus,
                                       "-singularity",
                                       image,
                                       *options,
                                       container=True)
                if expected is None:
                    self.assert_exit(result, 2)
                    self.assertIn("shared GPU jobs require", result.stderr)
                    self.assertFalse(self.work.exists())
                else:
                    self.assert_exit(result, 0)
                    text = (self.work/"submit_MPI_jobs.script").read_text()
                    self.assertIn("#SBATCH --image=docker:example/iebe:cuda\n", text)
                    self.assertIn(f"#SBATCH --qos={expected}\n", text)
                    self.assertIn(f"#SBATCH --cpus-per-task={cpus}\n", text)

    def test_osg_gpu_campaign_preserves_event_ids_and_checkpoints(self):
        image = "/ospool/ap40/data/example/iebe-cuda-v1.sif"
        bayes = self.directory/"posterior point.dat"
        bayes.write_text("analyze_HBT 0\n")
        self.assert_exit(
            self.generate("-c",
                          "osg",
                          "--gpu",
                          "-n",
                          "3",
                          "-n_hydro",
                          "2",
                          "-id",
                          "7",
                          "-seed",
                          "17",
                          "-n_th",
                          "2",
                          "-singularity",
                          image,
                          "-b",
                          bayes,
                          container=True), 0)
        submit = (self.work/"singularity.submit").read_text()
        for item in (
                "universe = container", f"container_image = osdf://{image}",
                "request_gpus = 1", "gpus_minimum_capability = 7.0",
                'require_gpus = DeviceName =!= "NVIDIA RTX A5000"',
                f"arguments = \"'{self.parameters.name}' $(first_event) 2 2 17 '{bayes.name}'\"",
                f"transfer_input_files = {self.parameters.name}, {bayes.name}, "
                "collect_job_results.py, measure_job_resources.py",
                "queue first_event from (\n7\n9\n11\n)",
                "transfer_checkpoint_files = checkpoint",
                'transfer_output_remaps = "RESULTS.h5=RESULTS_$(Process).h5"'):
            self.assertIn(item, submit)
        self.assertNotIn("transfer_container = False", submit)
        music = run_path(str(self.work/self.parameters.name))["music_dict"]
        self.assertEqual(music, {"gpu_backend": 3, "gpu_float": 1})
        wrapper = self.work/"run_singularity.sh"
        wrapper.write_text(wrapper.read_text().replace(
            "/opt/iEBE-MUSIC/generate_jobs.py", "true"))
        self.assert_exit(self.run_command(["bash", "-n", wrapper]), 0)
        native = self.work / "playground/event_0"
        native.mkdir(parents=True)
        self.assertEqual((self.work/bayes.name).read_text(), bayes.read_text())
        command = [
            "bash", wrapper, self.parameters.name, "7", "2", "2", "17",
            bayes.name
        ]
        self.write(native/"submit_job.script", "exit 73\n")
        result = subprocess.run(command,
                                cwd=self.work,
                                capture_output=True,
                                text=True)
        self.assert_exit(result, 73)
        self.assertRegex(result.stdout,
                         r"RESOURCE_USAGE .* final .*scratch_disk_kib=\d+")
        self.assertFalse((self.work / "RESULTS.h5").exists())
        for event in (7, 8):
            destination = (native if event == 7 else self.work) / f"EVENT_RESULTS_{event}"
            destination.mkdir()
            group = f"spvn_results_{event}"
            with h5py.File(destination / f"{group}.h5", "w") as archive:
                archive.create_group(group).create_dataset("value", data=event)
        for status in (71, 73):
            (self.work / "RESULTS.h5").unlink(missing_ok=True)
            self.write(native / "submit_job.script", f"exit {status}\n")
            result = subprocess.run(command, cwd=self.work, capture_output=True, text=True)
            self.assert_exit(result, status)
            with h5py.File(self.work / "RESULTS.h5") as archive:
                self.assertEqual(set(archive), {"spvn_results_7"})
        (self.work / "RESULTS.h5").unlink()
        self.write(native / "submit_job.script",
                   "touch EVENT_RESULTS_8.tar.gz\nexit 85\n")
        result = subprocess.run(command, cwd=self.work, capture_output=True, text=True)
        self.assert_exit(result, 85)
        self.assertRegex(result.stdout,
                         r"RESOURCE_USAGE .* final .*scratch_disk_kib=\d+")
        self.assertTrue((self.work / "checkpoint/EVENT_RESULTS_8.tar.gz").is_file())
        self.assertTrue((self.work / "checkpoint/EVENT_RESULTS_7").is_dir())
        self.write(native / "submit_job.script",
                   'set -e\ntest -f EVENT_RESULTS_8.tar.gz\n'
                   'mv ../../EVENT_RESULTS_8 .\n'
                   'dd if=/dev/zero of=scratch.bin bs=1024 count=1024\n')
        result = subprocess.run(command, cwd=self.work, capture_output=True, text=True)
        self.assert_exit(result, 0)
        final = next(
            line for line in result.stdout.splitlines()
            if line.startswith("RESOURCE_USAGE ") and " final " in line)
        self.assertGreaterEqual(int(final.split("scratch_disk_kib=")[1]), 1024)
        with h5py.File(self.work / "RESULTS.h5") as archive:
            self.assertEqual(set(archive), {"spvn_results_7", "spvn_results_8"})

    def test_osg_resource_monitor_counts_only_job_processes(self):
        monitor = run_path(
            str(self.package/"Cluster_supports/OSG/measure_job_resources.py"))
        proc = self.directory/"proc"
        for pid, parent, pages in (
                (10, 1, 3), (11, 10, 7), (12, 10, 12), (13, 11, 21),
                (14, 10, 100), (15, 14, 200), (16, 1, 400)):
            fields = ["S", str(parent), *["0"]*19, str(pages)]
            self.write(proc/str(pid)/"stat", f"{pid} (test ) process) "
                       + " ".join(fields))
        self.write(proc/"17/stat", "17 (incomplete) S 10")
        expected_kib = 43*os.sysconf("SC_PAGE_SIZE") // 1024
        self.assertEqual(monitor["job_rss_kib"](10, 14, proc), expected_kib)
        self.assertIsNone(monitor["job_rss_kib"](99, 14, proc))

    def test_standalone_osg_cli_generates_cpu_and_gpu_submit_files(self):
        command = [
            sys.executable,
            self.package/"Cluster_supports/OSG/generate_submission_script.py",
            "-param", self.parameters, "-n", "2", "-nev", "3", "-nth", "2",
            "-jobid", "run"
        ]
        image = "/ospool/example/iebe.sif"
        self.assert_exit(self.run_command(command + ["-singularity", image]), 0)
        default_cpu = self.directory/"osg_gpu"
        cpu = (default_cpu/"singularity.submit").read_text()
        self.assertIn("universe = container", cpu)
        self.assertIn(f"container_image = osdf://{image}\n", cpu)
        self.assertNotIn("+SingularityImage", cpu)
        self.assertIn("request_memory = 8 GB", cpu)
        self.assertIn("request_disk = 4 GB", cpu)
        self.assertNotIn("request_gpus", cpu)
        self.assertIn(
            f"arguments = \"'{self.parameters.name}' $(first_event) 3 2 0\"",
            cpu)
        self.assertIn("queue first_event from (\n0\n3\n)", cpu)
        self.assertIn(
            f"transfer_input_files = {self.parameters.name}, collect_job_results.py, "
            "measure_job_resources.py",
            cpu)

        with self.parameters.open("a") as config:
            config.write("music_dict = {'gpu_backend': 1, 'gpu_float': 0}\n")
        original = self.parameters.read_bytes()
        bayes = self.directory/"bayes point.txt"
        bayes.write_text("gpu_backend 2\ngpu_float 0\nanalyze_HBT 0\n")
        cpu_folder = self.directory/"cpu jobs"
        campaign = command + [
            "-id",
            "7",
            "-seed",
            "17",
            "-mem",
            "12",
            "-disk",
            "20",
            "-bayes",
            bayes,
            "-singularity",
            f"osdf://{image}",
        ]
        result = self.run_command(campaign + ["-w", cpu_folder])
        self.assert_exit(result, 0)
        configured_cpu = (cpu_folder/"singularity.submit").read_text()
        self.assertNotIn("request_gpus", configured_cpu)
        self.assertIn(
            f"arguments = \"'{self.parameters.name}' $(first_event) 3 2 17 '{bayes.name}'\"",
            configured_cpu)
        self.assertIn("queue first_event from (\n7\n10\n)", configured_cpu)
        self.assertIn("transfer_checkpoint_files = checkpoint", configured_cpu)
        self.assertEqual((cpu_folder/bayes.name).read_bytes(),
                         bayes.read_bytes())
        self.assertEqual((cpu_folder/self.parameters.name).read_bytes(),
                         original)
        result = self.run_command(campaign + ["-w", self.work, "--gpu"])
        self.assert_exit(result, 0)
        self.assertIn("condor_submit singularity.submit", result.stdout)
        submit = (self.work/"singularity.submit").read_text()
        gpu_requests = {
            "request_gpus = 1", "gpus_minimum_capability = 7.0",
            'require_gpus = DeviceName =!= "NVIDIA RTX A5000"'
        }
        self.assertEqual(
            [line for line in submit.splitlines() if line not in gpu_requests],
            configured_cpu.splitlines())
        for name in ("run_singularity.sh", "collect_job_results.py",
                     "measure_job_resources.py"):
            self.assertEqual((cpu_folder/name).read_bytes(),
                             (self.work/name).read_bytes())
        for item in (
                "universe = container", f"container_image = osdf://{image}",
                "request_gpus = 1", "gpus_minimum_capability = 7.0",
                'require_gpus = DeviceName =!= "NVIDIA RTX A5000"',
                "JobBatchName = iEBEMUSIC_run", "request_memory = 12 GB",
                "request_disk = 20 GB",
                f"arguments = \"'{self.parameters.name}' $(first_event) 3 2 17 '{bayes.name}'\"",
                f"transfer_input_files = {self.parameters.name}, {bayes.name}, "
                "collect_job_results.py, measure_job_resources.py",
                "queue first_event from (\n7\n10\n)"):
            self.assertIn(item, submit)
        for directive in (
                '+JobDurationCategory = "Medium"',
                "max_idle = 1000",
                "checkpoint_exit_code = 85",
                "periodic_remove = (ExitCode == 73)",
                "periodic_release = ((HoldReasonCode == 13 || HoldReasonCode == 26)"
                " && (time() - EnteredCurrentStatus) > 1200 )",
                "on_exit_hold = (ExitBySignal == True) || (ExitCode != 0 && ExitCode != 73)",
                "output = log/job.$(Cluster).$(Process).output",
                "stream_output = True",
                "error = log/job.$(Cluster).$(Process).error",
        ):
            self.assertIn(directive + "\n", cpu)
            self.assertIn(directive + "\n", submit)
        self.assertEqual((self.work/bayes.name).read_text(), "analyze_HBT 0\n")
        self.assertEqual(bayes.read_text(),
                         "gpu_backend 2\ngpu_float 0\nanalyze_HBT 0\n")
        self.assertEqual(self.parameters.read_bytes(), original)
        self.assertTrue((self.work/"log").is_dir())
        self.assertNotIn("transfer_container = False", submit)
        self.assert_exit(
            self.run_command(["bash", "-n", self.work/"run_singularity.sh"]), 0)

        worker = self.directory/"worker"
        self.assert_exit(
            self.run_command([
                sys.executable,
                self.package/"generate_jobs.py",
                "-c",
                "OSG",
                "-w",
                worker,
                "-par",
                self.work/self.parameters.name,
                "-b",
                self.work/bayes.name,
                "-id",
                "7",
                "-seed",
                "17",
                "--nocopy",
                "--continueFlag",
            ]), 0)
        music = (worker/"event_0/MUSIC/music_input_mode_2").read_text()
        self.assertIn("gpu_backend  3\n", music)
        self.assertIn("gpu_float  1\n", music)

        cvmfs = "/cvmfs/singularity.opensciencegrid.org/example/iebe:cuda"
        cvmfs_work = self.directory/"cvmfs jobs"
        result = self.run_command(command + [
            "-w",
            cvmfs_work,
            "-singularity",
            cvmfs,
            "--gpu",
        ])
        self.assert_exit(result, 0)
        submit = (cvmfs_work/"singularity.submit").read_text()
        self.assertIn(f"container_image = {cvmfs}", submit)
        self.assertIn("transfer_container = False", submit)
        self.assertIn("request_memory = 8 GB", submit)

    def test_osg_gpu_rejects_unstaged_container_images(self):
        standalone = [
            sys.executable,
            self.package/"Cluster_supports/OSG/generate_submission_script.py",
            "--gpu", "-param", self.parameters, "-w", self.work, "-singularity"
        ]
        for image in (self.image, "docker://example/iebe:cuda"):
            with self.subTest(image=image):
                for result in (self.run_command(standalone + [image]),
                               self.generate("-c",
                                             "osg",
                                             "--gpu",
                                             "-singularity",
                                             image,
                                             container=True)):
                    self.assert_exit(result, 2)
                    self.assertIn("Stage your .sif in your OSDF data",
                                  result.stderr)
                    self.assertFalse(self.work.exists())

        bayes = self.directory/"checkpoint"
        bayes.touch()
        image = "osdf:///ospool/example/iebe.sif"
        result = self.run_command(standalone + [image, "-bayes", bayes])
        self.assert_exit(result, 2)
        self.assertIn("Conflicting OSG job input name: checkpoint",
                      result.stderr)
        self.assertFalse(self.work.exists())

    def test_array_scripts_use_the_published_directory(self):
        for cluster in ("csd3", "roihu"):
            with self.subTest(cluster=cluster):
                self.work = self.directory / f"{cluster} campaign"
                self.assert_exit(self.generate("-c", cluster, "-n", "2",
                                               container=True), 0)
                submit = self.work / "submit_jobArr.script"
                self.assertIn("#SBATCH --array=0-1", submit.read_text())
                self.assertIn("cd -- '" + str(self.work) + "'/", submit.read_text())
                self.assert_exit(self.run_command(["bash", "-n", submit]), 0)

    def test_native_and_container_mpi_scripts_request_exact_job_count(self):
        for container in (False, True):
            for cluster in ("anvil", "nersc", "stampede2"):
                with self.subTest(container=container, cluster=cluster):
                    self.work = self.directory / f"{cluster} {container}"
                    self.assert_exit(
                        self.generate("-c", cluster, "-n", "3", "-n_th", "48",
                                      container=container), 0)
                    script = self.work / "submit_MPI_jobs.script"
                    text = script.read_text()
                    self.assertIn("cd -- '" + str(self.work) + "'", text)
                    self.assertRegex(text, r"(?m)^#SBATCH (--ntasks=|-n )3$")
                    self.assertNotIn("rm -fr", text)
                    if cluster == "nersc":
                        self.assertIn("#SBATCH --cpus-per-task=48\n", text)
                        self.assertIn("#SBATCH -C cpu\n", text)
                        self.assertRegex(
                            text, r'srun .*--cpus-per-task="\$SLURM_CPUS_PER_TASK" '
                            "python3 job_MPI_wrapper.py")
                    self.assert_exit(self.run_command(["bash", "-n", script]), 0)

    def mpi_stand_ins(self, ranks):
        """Run ranks as processes with a file-based stand-in for mpi4py."""
        self.write(self.bin / "mpi4py/__init__.py", "")
        self.write(self.bin / "mpi4py/MPI.py", f"""
import os, time
from pathlib import Path
MAX = max
class COMM_WORLD:
    @staticmethod
    def Get_rank():
        return int(os.environ["RANK"])
    @staticmethod
    def allreduce(value, op):
        folder = Path("ranks")
        (folder / "tmp{{}}".format(os.environ["RANK"])).write_text(str(value))
        os.replace(folder / ("tmp" + os.environ["RANK"]),
                   folder / os.environ["RANK"])
        while len(list(folder.glob("[0-9]*"))) < {ranks}:
            time.sleep(0.01)
        return op(int(f.read_text()) for f in folder.glob("[0-9]*"))
""")
        # Like a strict MPI launcher, kill the other ranks once one fails.
        self.write(self.bin / "launch.py", f"""
import os, shutil, subprocess, sys, time
shutil.rmtree("ranks", ignore_errors=True)
os.mkdir("ranks")
ranks = [subprocess.Popen([sys.executable, "job_MPI_wrapper.py"],
                          env=dict(os.environ, RANK=str(i), PYTHONPATH={str(self.bin)!r}))
         for i in range({ranks})]
status = 0
while any(rank.poll() is None for rank in ranks):
    if any(rank.poll() for rank in ranks):
        time.sleep(0.5)
        [rank.kill() for rank in ranks if rank.poll() is None]
    time.sleep(0.01)
sys.exit(max(abs(rank.poll()) for rank in ranks))
""")
        for name in ("ibrun", "mpirun", "srun"):
            self.write(self.bin / name, f"#!/bin/bash\nexec {sys.executable} "
                       f"{self.bin}/launch.py\n")
            (self.bin / name).chmod(0o700)
        for name in ("module", "set_io_param_batch"):
            self.write(self.bin / name, "#!/bin/bash\n")
            (self.bin / name).chmod(0o700)
        self.environment["SLURM_JOB_ID"] = "42"
        for name in ("WORK", "PROJECT", "SCRATCH"):
            self.environment[name] = str(self.directory / "store")
        for name in ("Anvil", "Stampede2"):
            self.write(self.directory / "store/iEBE-MUSIC/Cluster_supports"
                       / name / "bashrc", "")

    def test_mpi_campaign_with_a_failed_job_saves_the_finished_events(self):
        self.collection_tools()
        self.mpi_stand_ins(2)
        for container, cluster, gpu in ((False, "stampede2",
                                         False), (False, "anvil", False),
                                        (True, "stampede2",
                                         False), (True, "anvil", False),
                                        (True, "nersc", False), (True, "nersc",
                                                                 True)):
            with self.subTest(container=container, cluster=cluster, gpu=gpu):
                name = f"{cluster}_{container}" + ("_gpu" if gpu else "")
                self.work = self.directory/name
                store = self.directory/"store/RESULTS"
                options = []
                if gpu:
                    options = [
                        "--gpu", "-singularity", "docker:example/iebe:cuda"
                    ]
                    self.environment.update(SLURM_NTASKS="2",
                                            SLURM_CPUS_PER_TASK="1")
                    self.write(
                        self.bin/"srun", """#!/bin/bash
set -e
[[ "$*" == *"--mpi=none --gpus-per-task=1 --cpu-bind=threads --kill-on-bad-exit=0 --wait=0 "* ]] || exit 9
while [ "$1" != bash ]; do shift; done
SLURM_PROCID=0 "$@" & first=$!
SLURM_PROCID=1 "$@" & second=$!
status=0
wait "$first" || status=$?
wait "$second" || status=$?
exit "$status"
""")
                    shifter = self.bin/"shifter"
                    self.write(
                        shifter, '#!/bin/bash\n'
                        'test "$1" = --module=none || exit 9\n'
                        'shift\nexec "$@"\n')
                    shifter.chmod(0o700)
                self.assert_exit(
                    self.generate("-c",
                                  cluster,
                                  "-n",
                                  "2",
                                  *options,
                                  container=container), 0)
                # Job 0 fails at once, while job 1 is still running.
                result = ("RESULTS_$job.h5" if container else
                          "EVENT_RESULTS_$job/spvn_results_$job.h5")
                for job in range(2):
                    fail = "test -e ../fixed || exit 73" if job == 0 else "sleep 0.3"
                    self.write(self.work / f"event_{job}/submit_job.script",
                               f"job={job}\necho run >> runs\n{fail}\n"
                               f"mkdir -p EVENT_RESULTS_$job\n"
                               f"{sys.executable} -c \"import h5py, sys; "
                               "h5py.File(sys.argv[1], 'w')"
                               f".create_group('spvn_results_{job}')['value'] = {job}\""
                               f" {result}\n")
                command = ["bash", self.work / "submit_MPI_jobs.script"]
                completed = self.run_command(command)
                self.assert_exit(completed, 73)
                self.assertIn("event_0 failed with status 73", completed.stdout)
                partial = store / f"{name}_partial_42"
                with h5py.File(partial / f"{partial.name}.h5") as archive:
                    self.assertEqual(list(archive), ["spvn_results_1"])
                    self.assertEqual(archive["spvn_results_1/value"][()], 1)
                self.assertTrue((partial / self.parameters.name).is_file())
                self.assertEqual((partial / "model_parameters").is_dir(),
                                 not container)
                self.assertFalse((partial / "snapshot_results.py").exists())
                # Nothing was moved, so a resubmission collects everything once.
                self.assertTrue((self.work / "event_1"
                                 / result.replace("$job", "1")).is_file())
                self.assertFalse((store / name).exists())
                (self.work / "fixed").touch()
                self.assert_exit(self.run_command(command), 0)
                with h5py.File(store / f"{name}/{name}.h5") as archive:
                    self.assertEqual(set(archive),
                                     {"spvn_results_0", "spvn_results_1"})

    def test_snapshot_labels_repeated_events_and_skips_damaged_files(self):
        campaign = self.directory / "campaign"
        for job in range(3):
            folder = campaign / f"event_{job}/EVENT_RESULTS_0"
            folder.mkdir(parents=True)
            with h5py.File(folder / "spvn_results_0.h5", "w") as archive:
                archive.create_group("spvn_results_0")["value"] = job
        (campaign / "event_2/EVENT_RESULTS_0/spvn_results_0.h5").write_text("x")
        command = [sys.executable, ROOT / "utilities/snapshot_results.py",
                   campaign, self.directory / "copy"]
        result = self.run_command(command)
        self.assert_exit(result, 0)
        self.assertIn("Skipped", result.stderr)
        with h5py.File(self.directory / "copy/copy.h5") as archive:
            self.assertEqual({name: int(archive[name]["value"][()])
                              for name in archive},
                             {"spvn_results_0": 0, "spvn_results_0a": 1})
        # An existing snapshot is never replaced.
        self.assert_exit(self.run_command(command), 1)

    def minimum_bias_parameters(self, pattern="db {{x}}/AuAu_C{0:s}.h5"):
        self.parameters.write_text(
            "control_dict = {'initial_state_type': 'IPGlasma'}\n"
            "music_dict = {}\niss_dict = {}\n"
            "hadronic_afterburner_toolkit_dict = {'analyze_HBT': 0}\n"
            "ipglasma_dict = {'type': 'minimumbias',\n"
            f"                 'database_name_pattern': {pattern!r}}}\n")

    def read_plan(self):
        rows = [line.split("\t") for line in
                (self.work / "centrality_plan.tsv").read_text().splitlines()]
        return [(row[1], int(row[2]), int(row[3]), row[4]) for row in rows]

    def check_minimum_bias_plan(self, plan, first_event):
        widths = {"0-5": .05, "5-10": .05}
        events = {}
        for label, first, count, database in plan:
            self.assertEqual(database, f"db {{x}}/AuAu_C{label}.h5")
            events.setdefault(label, []).extend(range(first, first + count))
        self.assertEqual(len(events), 11)
        total = sum(map(len, events.values()))
        for label, ids in events.items():
            # every event of a bin is used once
            self.assertEqual(ids, list(range(first_event, first_event + len(ids))))
            self.assertAlmostEqual(len(ids)/total, widths.get(label, .1))

    def test_container_jobs_cover_all_centrality_bins(self):
        self.minimum_bias_parameters()
        result = self.generate("-n", "20", "-n_hydro", "3", "-id", "40",
                               container=True)
        self.assert_exit(result, 0)
        self.assertNotIn("Warning", result.stderr)
        plan = self.read_plan()
        self.check_minimum_bias_plan(plan, 40)
        native = {}
        for job, (label, first, count, database) in enumerate(plan):
            folder = self.work / f"event_{job}"
            script = (folder / "submit_job.script").read_text()
            self.assertIn(f" {first} {count} 1 1 -1 ||", script)
            self.assertIn(f"--expected {count}", script)
            settings = run_path(str(folder / self.parameters.name))["ipglasma_dict"]
            self.assertEqual(settings["type"], "fixed")
            native[label] = (folder / self.parameters.name, first, count, database)
        original = run_path(str(self.work / self.parameters.name))["ipglasma_dict"]
        self.assertEqual(original["type"], "minimumbias")
        # The generator in the container selects the planned database and events.
        for label in ("0-5", "50-60"):
            parameters, first, count, database = native[label]
            self.write(self.directory / database, "")
            worker = self.directory / f"worker {label}"
            self.assert_exit(self.run_command([
                sys.executable, self.package / "generate_jobs.py", "-c", "wsugrid",
                "-w", worker, "-par", parameters, "-id", str(first),
                "-n_hydro", str(count), "--nocopy"]), 0)
            job, start, events, path = (worker / "event_plan.tsv").read_text(
                ).strip().split("\t")
            self.assertEqual((int(start), int(events)), (first, count))
            self.assertEqual(Path(path).resolve(),
                             (self.directory / database).resolve())

    def test_osg_jobs_cover_all_centrality_bins(self):
        self.minimum_bias_parameters()
        image = "osdf:///ospool/example/iebe.sif"
        for standalone in (False, True):
            with self.subTest(standalone=standalone):
                self.work = self.directory / f"osg {standalone}"
                if standalone:
                    result = self.run_command([
                        sys.executable,
                        self.package / "Cluster_supports/OSG/generate_submission_script.py",
                        "-param", self.parameters, "-w", self.work,
                        "-singularity", image, "-n", "20", "-nev", "3"])
                else:
                    result = self.generate("-c", "osg", "--gpu", "-n", "20",
                                           "-n_hydro", "3", "-singularity",
                                           image, container=True)
                self.assert_exit(result, 0)
                plan = self.read_plan()
                self.check_minimum_bias_plan(plan, 0)
                submit = (self.work / "singularity.submit").read_text()
                queue = submit.split("queue first_event, n_events, centrality from (\n")[1]
                self.assertEqual(queue, "".join(
                    f"{first}, {count}, {label}\n"
                    for label, first, count, _ in plan) + ")\n")
                self.assertIn("$(first_event) $(n_events) ", submit)
                self.assertIn("transfer_input_files = centrality_$(centrality)/"
                              f"{self.parameters.name}, collect", submit)
                for label, _, _, database in plan:
                    settings = run_path(str(self.work / f"centrality_{label}"
                                            / self.parameters.name))["ipglasma_dict"]
                    self.assertEqual(settings["database_name_pattern"].format("XXX"),
                                     database)
                self.assertIn('--expected "$nHydroEvents"',
                              (self.work / "run_singularity.sh").read_text())

    def test_minimum_bias_setup_problems_are_reported(self):
        self.minimum_bias_parameters()
        result = self.generate("-n", "4", container=True)
        self.assert_exit(result, 0)
        self.assertIn("not distributed as minimum bias", result.stderr)
        for pattern in ("AuAu.h5", "AuAu_{name}.h5"):
            self.minimum_bias_parameters(pattern)
            for container in (False, True):
                self.work = self.directory / f"invalid {container}"
                result = self.generate("-n", "20", container=container)
                self.assert_exit(result, 2)
                self.assertIn("database_name_pattern", result.stderr)
                self.assertFalse(self.work.exists())

    def test_native_minimum_bias_starts_every_bin_at_the_requested_event(self):
        self.minimum_bias_parameters()
        for label in ("0-5", "5-10", "10-20", "20-30", "30-40", "40-50",
                      "50-60", "60-70", "70-80", "80-90", "90-100"):
            self.write(self.directory / f"db {{x}}/AuAu_C{label}.h5", "")
        self.assert_exit(self.generate("-n", "20", "-n_hydro", "3", "-id", "7",
                                       "--nocopy"), 0)
        rows = [line.split("\t") for line in
                (self.work / "event_plan.tsv").read_text().splitlines()]
        self.check_minimum_bias_plan(
            [(Path(row[3]).stem.removeprefix("AuAu_C"), int(row[1]), int(row[2]),
              "/".join(Path(row[3]).parts[-2:])) for row in rows], 7)

    def test_container_collection_keeps_outputs_with_equal_event_ids(self):
        self.collection_tools("collect_events_singularity.sh")
        for job in range(2):
            folder = self.directory / f"run/event_{job}"
            temp = folder / "temp/playground_x"
            self.write(temp / "URQMD_RESULTS/particle_list_0.bin", str(job))
            self.write(temp / "HYDRO_RESULTS/hydro_results_0/surface.dat", str(job))
            with h5py.File(folder / f"RESULTS_{job}.h5", "w") as archive:
                archive.create_group("spvn_results_0")["value"] = job
        self.write(self.directory / "run/parameters.py", "")
        self.assert_exit(self.run_command(
            ["bash", "./collect_events_singularity.sh", "run", "out"]), 0)
        out = self.directory / "out/run"
        with h5py.File(out / "run.h5") as archive:
            self.assertEqual(sorted(int(archive[g]["value"][()]) for g in archive),
                             [0, 1])
        for pattern in ("URQMD_RESULTS/*", "HYDRO_RESULTS/*/surface.dat"):
            self.assertEqual(sorted(f.read_text() for f in out.glob(pattern)),
                             ["0", "1"])

    def test_compile_script_stops_at_the_first_failure(self):
        packages = ("3dMCGlauber", "ipglasma", "kompost", "MUSIC", "iSS",
                    "hadronic_afterburner_toolkit")
        codes = self.directory / "build"
        for name in packages:
            (codes / f"{name}_code").mkdir(parents=True)
        shutil.copy2(ROOT / "codes/compile_code_packages.sh", codes)
        for name in ("MUSIC_code/example_inputfiles/IPGlasma_2D/music_input_mode_2",
                     "MUSIC_code/utilities/sweeper.sh",
                     "hadronic_afterburner_toolkit_code/parameters.dat",
                     "hadronic_afterburner_toolkit_code/ebe_scripts/x.cpp"):
            self.write(codes / name, "")
        stub = (
            '#!/bin/bash\n'
            'echo "$(basename "$0") $PWD" >> "$BUILD_LOG"\n'
            'if [ "$(basename "$0")" = "$FAIL_TOOL" ] && '
            '[[ "$PWD" == */"$FAIL_PACKAGE"_code* ]]; then exit 2; fi\n'
            # MUSIC's CMake extracts the photon rate tables.
            'for arg in "$@"; do if [ "$arg" = -Dphoton_emission=ON ]; '
            'then mkdir -p photon_emission_upstream/ph_rates; fi; done\n'
            'while [ $# -gt 0 ]; do\n'
            '    if [ "$1" = -o ]; then touch "$2"; fi\n    shift\ndone\n')
        for name in ("cmake", "make", "g++"):
            self.write(self.bin / name, stub)
            (self.bin / name).chmod(0o700)
        lhapdf = codes / "3dMCGlauber_code/get_LHAPDF.sh"
        self.write(lhapdf, "#!/bin/bash\nexit 1\n")
        lhapdf.chmod(0o700)
        log = self.directory / "build.log"
        self.environment["BUILD_LOG"] = str(log)
        # The HRG4D download runs after the iSS build; it may fail.
        self.write(codes / "iSS_code/iSS_tables/download_HRG4D_tables.sh",
                   'echo "download_HRG4D_tables.sh $PWD" >> "$BUILD_LOG"\n'
                   'exit "${HRG4D_STATUS:-0}"\n')

        def build(package="none", tool="none"):
            log.unlink(missing_ok=True)
            self.environment.update(FAIL_PACKAGE=package, FAIL_TOOL=tool)
            return subprocess.run(["bash", "compile_code_packages.sh"], cwd=codes,
                                  env=self.environment, capture_output=True, text=True)

        result = build()
        self.assert_exit(result, 0)
        self.assertIn("get_LHAPDF.sh failed", result.stdout)
        steps = [line.split()[0] for line in log.read_text().splitlines()]
        iss_install = max(index for index, line in enumerate(
            log.read_text().splitlines()) if "/iSS_code/build" in line)
        self.assertEqual(steps[iss_install + 1], "download_HRG4D_tables.sh")
        self.environment["HRG4D_STATUS"] = "1"
        result = build()
        self.assert_exit(result, 0)
        self.assertIn("download_HRG4D_tables.sh failed", result.stdout)
        del self.environment["HRG4D_STATUS"]
        failures = [(name, "make") for name in packages]
        failures += [(name, "cmake") for name in packages if name != "kompost"]
        failures.append(("hadronic_afterburner_toolkit", "g++"))
        for package, tool in failures:
            with self.subTest(package=package, tool=tool):
                self.assert_exit(build(package, tool), 2)
                self.assertTrue(log.read_text().splitlines()[-1].startswith(
                    f"{tool} "))
                self.assertIn(f"/{package}_code", log.read_text().splitlines()[-1])
        # The default CUDA architectures are limited to those nvcc supports.
        self.write(self.bin / "cmake", (self.bin / "cmake").read_text().replace(
            "#!/bin/bash\n", '#!/bin/bash\nprintf "%s\\n" "$@" >> "$BUILD_LOG"\n'))
        (self.bin / "cmake").chmod(0o700)
        default = ["70", "75", "80", "86", "89", "90", "100", "120"]
        for codes_supported, requested, expected in (
                (default + ["52", "90a", "100a"], "",
                 "70-real;75-real;80-real;86-real;89-real;90-real;100-real;120"),
                (["50"] + default[:6], "",
                 "70-real;75-real;80-real;86-real;89-real;90"),
                (default[1:] + ["121"], "",
                 "75-real;80-real;86-real;89-real;90-real;100-real;120"),
                ([], "", "70-real;75-real;80-real;86-real;89-real;90-real;100-real;120"),
                (default, "80;90", "80;90")):
            with self.subTest(supported=codes_supported, requested=requested):
                self.write(self.bin / "nvcc", "#!/bin/bash\n" + "".join(
                    f"echo sm_{code}\n" for code in codes_supported)
                    + ("" if codes_supported else "exit 1\n"))
                (self.bin / "nvcc").chmod(0o700)
                self.environment["CUDAARCHS"] = requested
                self.assert_exit(build(), 0)
                self.assertIn(f"-DCMAKE_CUDA_ARCHITECTURES={expected}",
                              log.read_text().splitlines())
        for name in ("osg", "ubuntu"):
            self.assertIn('ARG CUDAARCHS="70-real;75-real;80-real;86-real;89-real;'
                          '90-real;100-real;120"\n',
                          (ROOT / f"docker/Dockerfile_{name}_cuda").read_text())
        # MUSIC is built with the photon emission unless it is switched off.
        for setting, expected in (("", "ON"), ("OFF", "OFF"), ("on", "ON")):
            with self.subTest(photon_emission=setting):
                self.environment["MUSIC_PHOTON_EMISSION"] = setting
                self.assert_exit(build(), 0)
                arguments = log.read_text().splitlines()
                self.assertIn(f"-Dphoton_emission={expected}", arguments)
                # MUSIC's CMake downloads the photon package itself.
                self.assertFalse(
                    any(
                        argument.startswith("-DPHOTON_EMISSION_SOURCE_DIR")
                        for argument in arguments))
                self.assertEqual((codes/"MUSIC_code/ph_rates").is_dir(),
                                 expected == "ON")
        for name in ("osg", "ubuntu"):
            self.assertIn("ARG MUSIC_PHOTON_EMISSION=ON\n",
                          (ROOT/f"docker/Dockerfile_{name}_cuda").read_text())
        for name in ("docker-publish", "docker-publish-tags"):
            self.assertIn("MUSIC_PHOTON_EMISSION=ON\n",
                          (ROOT/f".github/workflows/{name}.yml").read_text())
        # Staging the runtime files is part of the build.
        (codes / "MUSIC_code/utilities/sweeper.sh").unlink()
        self.assertNotEqual(build().returncode, 0)

    def test_wsu_restart_resubmits_only_jobs_without_results(self):
        # Job IDs name the answer of the queue.
        for name, body in (
                ("squeue", 'case "${@: -1}" in\n'
                 '    *running*) echo "1 primary event_0 R" ;;\n'
                 '    *gone*) echo "slurm_load_jobs error: Invalid job id specified" >&2; exit 1 ;;\n'
                 '    *down*) echo "Unable to contact slurm controller" >&2; exit 1 ;;\n'
                 '    *) [ "$1" = --noheader ] || echo "JOBID PARTITION" ;;\n'
                 'esac'),
                ("sbatch", 'basename "$PWD" >> ../submitted\necho "$*" >> ../options\n'
                 '[ ! -e ../reject ] || exit 1\n'
                 'echo "Submitted batch job 99"')):
            self.write(self.bin / name, f"#!/bin/bash\n{body}\n")
            (self.bin / name).chmod(0o700)
        script = ROOT / "Cluster_supports/WSUgrid/check_and_restart_running_jobs.sh"

        def run(campaign, *queue):
            (campaign / "submitted").unlink(missing_ok=True)
            result = self.run_command(["bash", script, str(campaign) + "/", *queue])
            submitted = campaign / "submitted"
            return result, (submitted.read_text().split()
                            if submitted.exists() else [])

        # (answer of the queue, events with results)
        jobs = [("ended", ""), ("running", ""), ("ended", "45"), ("ended", "6"),
                ("gone", "89"), ("gone", "8"), ("down", ""), ("", "")]
        native = self.directory / "native campaign"
        for job, (job_id, done) in enumerate(jobs):
            folder = native / f"event_{job}"
            self.write(folder / "submit_job.script", "")
            if job_id:
                self.write(folder / "job_id", f"{job_id}\n")
            for event in done:
                self.write(folder / f"EVENT_RESULTS_{event}/spvn_results_{event}.h5", "x")
            (folder / "EVENT_RESULTS_7").mkdir(exist_ok=True)
        starts = [0, 2, 4, 6, 8, 8, 12, 14]
        self.write(native / "event_plan.tsv", "".join(
            f"{job}\t{start}\t2\tself\n" for job, start in enumerate(starts)))
        result, submitted = run(native)
        self.assert_exit(result, 1)
        self.assertIn("cannot check job down", result.stdout)
        self.assertEqual(submitted, ["event_0", "event_3", "event_5", "event_7"])
        self.assertEqual((native / "event_0/job_id").read_text(), "99\n")
        self.assertIn("-q requeue submit_job.script", (native / "options").read_text())
        # A rejected submission keeps the previous job ID.
        (native / "reject").touch()
        result, submitted = run(native, "gpu")
        self.assert_exit(result, 1)
        self.assertEqual((native / "event_0/job_id").read_text(), "99\n")
        self.assertIn("-q gpu submit_job.script", (native / "options").read_text())

        container = self.directory / "container campaign"
        for job, output in enumerate(("RESULTS_0.h5", "PARTIAL_RESULTS_1.h5",
                                      "PARTIAL_COLLECTED")):
            for name in ("submit_job.script", "job_id", "collect_job_results.py",
                         output):
                self.write(container / f"event_{job}/{name}", "ended\n")
        result, submitted = run(container)
        self.assert_exit(result, 0)
        self.assertEqual(submitted, ["event_1"])

        legacy = self.directory / "legacy campaign"
        for job, done in enumerate(("0", "")):
            folder = legacy / f"event_{job}"
            self.write(folder / "submit_job.script", "")
            self.write(folder / "job_id", "ended\n")
            (folder / f"EVENT_RESULTS_{job}").mkdir()
            for event in done:
                self.write(folder / f"EVENT_RESULTS_{event}/spvn_results_{event}.h5", "x")
        result, submitted = run(legacy)
        self.assert_exit(result, 0)
        self.assertEqual(submitted, ["event_1"])

    def test_native_nersc_jobs_use_perlmutter_cpu_nodes(self):
        for node_type in ("knl", "haswell"):
            result = self.generate("-c", "nersc", "--node_type", node_type)
            self.assert_exit(result, 2)
            self.assertIn("not available on NERSC", result.stderr)
            self.assertFalse(self.work.exists())
        self.assert_exit(self.generate("-c", "nersc", "-n", "9", "-n_th", "64"), 0)
        text = (self.work / "submit_MPI_jobs.script").read_text()
        for line in ("#SBATCH -N 3\n", "#SBATCH --ntasks=9\n",
                     "#SBATCH --ntasks-per-node=4\n", "#SBATCH -C cpu\n"):
            self.assertIn(line, text)

    def test_generated_eos_tables_stay_out_of_the_shared_folder(self):
        import pickle
        import numpy as np
        database = self.package / "EOS_database"
        database.mkdir()
        for index, name in enumerate(("EoS.pkl", "eta_s.pkl", "zeta_s.pkl")):
            with (database / name).open("wb") as output:
                pickle.dump({"0003": np.full(2, index + 1.)}, output)
        # Another generation's files in the shared folder must survive.
        tables = {"EoS": 1., "shear": 2., "bulk": 3.}
        for name in tables:
            self.write(self.directory / f"{name}_0003.bin", "other")
            # Links of the job to shared tables must not be written through.
            for shared in ("0003", "1DGen"):
                self.write(self.package / f"codes/MUSIC_code/EOS/{name}_{shared}.bin",
                           "shared")
        with self.parameters.open("a") as config:
            config.write("control_dict.update(EOSType=42, EOSId=3)\n")
        self.assert_exit(self.generate("-n", "2", "--nocopy"), 0)
        for name, value in tables.items():
            self.assertEqual((self.directory / f"{name}_0003.bin").read_text(), "other")
            for shared in ("0003", "1DGen"):
                self.assertEqual((self.package / "codes/MUSIC_code/EOS"
                                  / f"{name}_{shared}.bin").read_text(), "shared")
            for job in range(2):
                folder = self.work / f"event_{job}"
                table = folder / f"MUSIC/EOS/{name}_1DGen.bin"
                self.assertFalse(table.is_symlink())
                self.assertEqual(np.fromfile(table).tolist(), [value]*2)
                self.assertFalse((folder / f"{name}_0003.bin").exists())
