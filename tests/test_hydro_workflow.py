"""Workflow regressions using generated jobs and small stand-ins for the solvers."""

from contextlib import contextmanager
import gzip
import importlib.util
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tarfile
import time
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import patch

import h5py
import numpy as np

import generate_jobs
from Cluster_supports.OSG import generate_submission_script


ROOT = Path(__file__).resolve().parents[1]
DRIVER = ROOT / "codes/hydro_plus_transport_driver.py"
FETCH_UTILITIES = [
    ROOT / "utilities" / f"{model}_database" /
    f"fetch_{model}_event_from_hdf5_database.py"
    for model in ("IPGlasma", "3DMCGlauber")
]
with patch.object(sys, "path",
                  [str(filename.parent) for filename in FETCH_UTILITIES]
                  + sys.path):
    spec = importlib.util.spec_from_file_location("hydro_driver", DRIVER)
    driver = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(driver)


@contextmanager
def working_directory(folder):
    original = Path.cwd()
    os.chdir(folder)
    try:
        yield
    finally:
        os.chdir(original)


class HydroWorkflowTests(TestCase):

    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.job = Path(temporary.name)
        self.event = self.job / "EVENT_RESULTS_0"
        self.archive = self.event / "spvn_results_0.h5"
        for filename in (DRIVER, *FETCH_UTILITIES):
            shutil.copyfile(filename, self.job / filename.name)

        for folder in ("MUSIC/initial", "3dMCGlauber", "kompost", "ipglasma",
                       "hadronic_afterburner_toolkit", "Trasport_ev_0/iSS",
                       "Trasport_ev_1/iSS"):
            (self.job / folder).mkdir(parents=True)
        self.write("kompost/setup.ini", "[KoMPoSTInputs]\ntIn = 0.1\n")
        self.write("ipglasma/input", "seed -1\n")
        for worker in range(2):
            self.write(f"Trasport_ev_{worker}/iSS/iSS_parameters.dat",
                       "randomSeed = 10\n")
        self.executable("MUSIC/MUSIChydro", self.music())
        self.executable("MUSIC/sweeper.sh", """
mkdir "$1"
mv run.log "$1"
for file in *.dat music_input; do
    if [ -f "$file" ]; then mv "$file" "$1"; fi
done
""")
        for worker in range(2):
            self.executable(f"Trasport_ev_{worker}/iSS/iSS.e",
                            f"printf '{worker}' > particle_samples.bin")
        self.analysis()
        generate_jobs.generate_script_hydro(str(self.job), 2, True)
        generate_jobs.generate_script_afterburner(str(self.job), False, 1, "")
        generate_jobs.generate_script_analyze_spvn(str(self.job), "")
        generate_jobs.generate_script_kompost(str(self.job), 2, "")
        generate_jobs.generate_script_ipglasma(str(self.job), 2, 0, "")

    @staticmethod
    def music(photons=True, status=0):
        """A MUSIC stand-in; like MUSIC, it writes the spectra to results/."""
        emission = ("mkdir -p results\necho 1 > results/test_Spvn.dat\n"
                    if photons else "")
        failure = f"exit {status}\n" if status else ""
        return f"""
test -s initial/strings.dat || test -s initial/epsilon-u-Hydro.dat || exit 9
printf 'surface' > surface.dat
printf 'start time' > music_input
echo 'MUSIC solver diagnostic'
{emission}{failure}"""

    def write(self, name, content):
        filename = self.job / name
        filename.parent.mkdir(parents=True, exist_ok=True)
        filename.write_text(content)

    def executable(self, name, body):
        self.write(name, "#!/bin/bash\n" + body + "\n")
        (self.job / name).chmod(0o755)

    def analysis(self, extra_command="", status=0, *, gzip_output=False,
                 expected="01"):
        outputs = "\n".join(
            f"printf '# units\\n1 2\\n' > results/{filename}"
            for filename in driver.REQUIRED_ANALYSIS_FILES)
        read_samples = ("gzip -cd results/particle_samples.gz" if gzip_output
                        else "cat results/particle_list.bin")
        self.executable(
            "hadronic_afterburner_toolkit/hadronic_afterburner_tools.e",
            f'test "$({read_samples})" = {expected} || exit 8\n'
            f"{extra_command}\n{outputs}\nexit {status}")

    def submit(self, initial_type="3DMCGlauber_dynamical", database="self",
               photons=False, polarization=False, afterburner="decay",
               first_event=0, n_hydro=1, pipeline=False,
               centrality_bins=None):
        parameters = SimpleNamespace(
            control_dict=dict(save_ipglasma_results=False,
                              save_kompost_results=True,
                              save_hydro_surfaces=True,
                              save_UrQMD_files=True,
                              compute_polarization=polarization,
                              compute_photon_emission=photons,
                              averaged_source_centrality_bins=centrality_bins),
            kompost_dict={"KoMPoSTInputs": {"OutputFileTag": "custom_kompost"}},
        )
        generate_jobs.generate_full_job_script(
            "local", str(self.job), str(database), initial_type, n_hydro,
            first_event, 2, 2, parameters, afterburner, pipeline_hydro=pipeline)
        return subprocess.run(["bash", "submit_job.script"], cwd=self.job,
                              text=True, capture_output=True, check=False)

    def assert_exit(self, result, status):
        self.assertEqual(result.returncode, status, result.stdout + result.stderr)

    def glauber(self):
        self.executable("3dMCGlauber/3dMCGlb.e", """
printf '1 2\n' > strings_event_0.dat
printf '3 4\n' > spectators_event_0.dat
printf '5 6\n' > binaryCollisions_event_0.dat
printf '0.25\n' > rapidity_shift.dat
""")

    def test_resume_reuses_archived_glauber_and_hydro(self):
        checkpoint = self.job / "EVENT_RESULTS_0.tar.gz"
        self.write("EVENT_RESULTS_0/strings_0.dat", "1 2\n")
        self.write("EVENT_RESULTS_0/spectators_0.dat", "3 4\n")
        self.write("EVENT_RESULTS_0/binaryCollisions_event_0.dat", "5 6\n")
        self.write("EVENT_RESULTS_0/rapidity_shift.dat", "0.25\n")
        self.write(f"EVENT_RESULTS_0/hydro_results_0/{driver.STAGE_COMPLETE}", "")
        self.write("EVENT_RESULTS_0/hydro_results_0/surface.dat", "surface")
        self.write("EVENT_RESULTS_0/hydro_results_0/music_input", "music input")
        with working_directory(self.job), self.assertRaises(SystemExit) as exit:
            driver.checkPoint(0, checkpoint.name, self.event.name)
        self.assertEqual(exit.exception.code, 85)
        shutil.rmtree(self.event)
        self.executable("MUSIC/MUSIChydro", "exit 9")
        self.executable("3dMCGlauber/3dMCGlb.e", "exit 9")
        self.analysis('test "$(cat rapidity_shift.dat)" = 0.25 || exit 9')
        for worker in range(2):
            self.executable(
                f"Trasport_ev_{worker}/iSS/iSS.e",
                f'test "$(cat results/spectators.dat)" = "3 4" || exit 9\n'
                f"printf '{worker}' > particle_samples.bin")
        self.assert_exit(self.submit(), 0)
        self.assertFalse(checkpoint.exists())
        self.assertEqual((self.job / "MUSIC/initial/strings.dat").read_text(),
                         "1 2\n")
        self.assertEqual((self.event / "particle_list_0.bin").read_bytes(),
                         b"01")
        with h5py.File(self.archive) as output:
            self.assertEqual(output["spvn_results_0/spectators_0.dat"][:].tolist(),
                             [3, 4])

    def test_generated_entry_stages_database_glauber_and_retries_bad_hydro(self):
        database = self.job / "glauber fixtures.h5"
        with h5py.File(database, "w") as source:
            strings = source.create_dataset("strings_event_0.dat",
                                            data=np.arange(21).reshape(1, 21))
            strings.attrs["header"] = np.bytes_("# test")
        hydro = self.event / "hydro_results_0"
        self.write("EVENT_RESULTS_0/hydro_results_0/run.log",
                   "MUSIC run is Finished.\n")
        self.write("EVENT_RESULTS_0/hydro_results_0/surface.dat", "legacy surface")
        self.write("EVENT_RESULTS_0/hydro_results_0/music_input", "legacy parameters")
        self.assert_exit(self.submit(database=database), 0)
        self.assertEqual((hydro / "surface.dat").read_text(), "surface")
        self.assertTrue((hydro / driver.STAGE_COMPLETE).is_file())
        staged = np.loadtxt(self.job / "MUSIC/initial/strings.dat")
        np.testing.assert_array_equal(staged, np.arange(21))

    def test_replacing_incomplete_glauber_invalidates_downstream_results(self):
        self.glauber()
        self.write("hadronic_afterburner_toolkit/parameters.dat",
                   "readRapidityShiftFromFile = 1\n")
        self.write("EVENT_RESULTS_0/strings_0.dat", "old collision")
        self.write("EVENT_RESULTS_0/spectators_0.dat", "old spectators")
        self.write("EVENT_RESULTS_0/binaryCollisions_event_0.dat", "old binary")
        self.write(f"EVENT_RESULTS_0/hydro_results_0/{driver.STAGE_COMPLETE}", "")
        self.write("EVENT_RESULTS_0/hydro_results_0/surface.dat", "old surface")
        self.write("EVENT_RESULTS_0/hydro_results_0/music_input", "old parameters")
        self.write("EVENT_RESULTS_0/particle_list_0.bin", "old particle list")
        self.write("EVENT_RESULTS_0/particle_list_0.bin.complete", "")
        self.assert_exit(self.submit(), 0)
        self.assertEqual(
            (self.event / "hydro_results_0/surface.dat").read_text(), "surface")
        self.assertEqual((self.event / "particle_list_0.bin").read_bytes(),
                         b"01")
        self.assertEqual((self.event / "rapidity_shift.dat").read_text(),
                         "0.25\n")

    def test_kompost_custom_tag_and_failure_are_passed_through(self):
        self.executable("ipglasma/ipglasma", "echo 1 > Tmunu-t0.1-0.dat")
        filename = driver.kompost_output_name("custom_kompost")
        self.executable("kompost/KoMPoST.exe", f"echo 42 > {filename}\nexit 9")
        self.assert_exit(self.submit(initial_type="IPGlasma+KoMPoST"), 73)
        self.assertFalse((self.event / "kompost_results_0").exists())
        self.executable("kompost/KoMPoST.exe", f"echo 42 > {filename}")
        self.assert_exit(self.submit(initial_type="IPGlasma+KoMPoST"), 0)
        with h5py.File(self.archive) as output:
            self.assertEqual(output[f"spvn_results_0/{filename}"][()], 42)

    def test_failed_afterburner_cannot_publish_partial_samples(self):
        self.glauber()
        generate_jobs.generate_script_afterburner(str(self.job), False, 2, "")
        self.analysis(expected="0011")
        self.executable("Trasport_ev_1/iSS/iSS.e", """
if [ -e ../first_iteration ]; then exit 9; fi
touch ../first_iteration
printf '1' > particle_samples.bin
""")
        self.assert_exit(self.submit(), 73)
        self.assertFalse((self.event / "particle_list_0.bin").exists())
        self.assertFalse(self.archive.exists())
        self.executable("Trasport_ev_1/iSS/iSS.e", "printf '1' > particle_samples.bin")
        self.assert_exit(self.submit(), 0)
        self.assertEqual((self.event / "particle_list_0.bin").read_bytes(),
                         b"0011")

    def sampler_seeds(self, first_event=0, n_hydro=1):
        log = self.job / "sampler_seeds"
        log.unlink(missing_ok=True)
        for worker in range(2):
            self.executable(f"Trasport_ev_{worker}/iSS/iSS.e",
                            'echo "$1" >> ../../sampler_seeds\n'
                            f"printf '{worker}' > particle_samples.bin")
        for event in range(first_event, first_event + n_hydro):
            shutil.rmtree(self.job / f"EVENT_RESULTS_{event}", ignore_errors=True)
        self.assert_exit(self.submit(first_event=first_event, n_hydro=n_hydro), 0)
        return sorted(int(line.removeprefix("randomSeed="))
                      for line in log.read_text().split())

    def test_fixed_sampler_seeds_are_distinct_and_reproducible(self):
        self.glauber()
        self.analysis(expected="000111")
        generate_jobs.generate_script_afterburner(str(self.job), False, 3, "")
        together = self.sampler_seeds(n_hydro=2)
        self.assertEqual(len(set(together)), 12)
        self.assertTrue(all(1 <= seed <= 2**30 for seed in together))
        # Seeds follow the event ID and not the position in the job.
        self.assertEqual(sorted(self.sampler_seeds(0) + self.sampler_seeds(1)),
                         together)
        for base in (0, 11):
            for worker in range(2):
                self.write(f"Trasport_ev_{worker}/iSS/iSS_parameters.dat",
                           f"randomSeed = {base}\n")
            self.assertFalse(set(self.sampler_seeds()) & set(together))
        for worker in range(2):
            self.write(f"Trasport_ev_{worker}/iSS/iSS_parameters.dat",
                       "randomSeed = -1\n")
        self.assertEqual(self.sampler_seeds(), [-1]*6)

    def test_afterburner_script_without_event_seed_separates_workers(self):
        seeds = []
        for worker in range(2):
            self.executable(f"Trasport_ev_{worker}/iSS/iSS.e",
                            'echo "$1" >> ../../sampler_seeds\n'
                            "printf x > particle_samples.bin")
            for base in (0, 10):
                self.write(f"Trasport_ev_{worker}/iSS/iSS_parameters.dat",
                           f"randomSeed = {base}\n")
                hydro = self.job / f"Trasport_ev_{worker}/hydro_event"
                hydro.mkdir()
                for name in ("surface.dat", "music_input"):
                    (hydro / name).write_text("x")
                self.assert_exit(subprocess.run(
                    ["bash", "run_afterburner.sh", str(worker)], cwd=self.job,
                    text=True, capture_output=True), 0)
        seeds = (self.job / "sampler_seeds").read_text().split()
        self.assertEqual(len(set(seeds)), 4)
        self.assertTrue(all(1 <= int(seed.removeprefix("randomSeed=")) <= 2**30
                            for seed in seeds))

    def glauber_seeds(self, first_event=0, n_hydro=1):
        log = self.job / "glauber_seeds"
        log.unlink(missing_ok=True)
        for folder in self.job.glob("EVENT_RESULTS_*"):
            shutil.rmtree(folder)
        self.glauber()
        executable = self.job / "3dMCGlauber/3dMCGlb.e"
        self.executable("3dMCGlauber/3dMCGlb.e",
                        'echo "$3" >> ../glauber_seeds\n'
                        + executable.read_text())
        self.assert_exit(self.submit(database="fixCentrality",
                                     first_event=first_event,
                                     n_hydro=n_hydro), 0)
        return [int(seed) for seed in log.read_text().split()]

    def test_glauber_seeds_follow_the_base_seed_and_event_id(self):
        self.write("3dMCGlauber/input", "useQuarks  1\nseed  5\n")
        together = self.glauber_seeds(0, 3)
        self.assertEqual(len(set(together)), 3)
        self.assertTrue(all(1 <= seed <= 2**30 for seed in together))
        self.assertEqual([self.glauber_seeds(event)[0] for event in range(3)],
                         together)
        self.write("3dMCGlauber/input", "seed  0\n")
        self.assertFalse(set(self.glauber_seeds(0, 3)) & set(together))
        self.write("3dMCGlauber/input", "seed  -1\n")
        self.assertEqual(self.glauber_seeds(0, 2), [-1, -1])
        seeds = {driver.stage_seed(5, "3dMCGlauber", event)
                 for event in range(100000)}
        self.assertEqual(len(seeds), 100000)

    def test_integrated_urqmd_rejects_legacy_cache_and_failed_worker_output(self):
        self.glauber()
        self.analysis(status=9)
        self.assert_exit(self.submit(afterburner="urqmd"), 73)
        self.write("EVENT_RESULTS_0/particle_list_0.bin", "legacy binary")
        self.write("EVENT_RESULTS_0/particle_list_0.bin.complete", "")
        script = "Trasport_ev_1/iSS/iSS.e"
        self.executable(script, "printf '1' > particle_samples.bin\nexit 9")
        self.assert_exit(self.submit(afterburner="urqmd"), 73)
        self.assertFalse((self.event / "particle_list_0.bin").exists())
        self.executable(script, "printf '1' > particle_samples.bin")
        self.assert_exit(self.submit(afterburner="urqmd"), 73)
        self.assertEqual((self.event / "particle_list_0.bin").read_bytes(),
                         b"01")
        self.analysis()
        self.executable(script, "exit 9")
        result = self.submit(afterburner="urqmd")
        self.assert_exit(result, 0)
        self.assertIn("Reusing afterburner results", result.stdout)

    def test_photon_and_analysis_failures_do_not_publish_results(self):
        self.glauber()
        hydro = self.event/"hydro_results_0"
        # MUSIC must write the photon spectra when they are requested.
        self.executable("MUSIC/MUSIChydro", self.music(photons=False))
        result = self.submit(photons=True)
        self.assert_exit(result, 73)
        self.assertIn("MUSIC wrote no photon spectra", result.stdout)
        self.assertFalse(hydro.exists())
        self.assertFalse((self.job/"MUSIC/results").exists())
        self.executable("MUSIC/MUSIChydro", self.music(status=9))
        self.assert_exit(self.submit(photons=True), 73)
        self.assertFalse(hydro.exists())
        # The spectra are collected with the other MUSIC outputs.
        self.executable("MUSIC/MUSIChydro", self.music())
        self.analysis(status=9)
        self.assert_exit(self.submit(photons=True), 73)
        self.assertFalse((self.event / "spvn_results_0").exists())
        self.assertEqual((hydro/"test_Spvn.dat").read_text(), "1\n")
        self.assertFalse((self.job/"MUSIC/results").exists())
        self.assertFalse((self.event/"photon_results_0").exists())
        self.executable("MUSIC/MUSIChydro", "exit 9")
        self.analysis()
        self.assert_exit(self.submit(photons=True), 0)
        with h5py.File(self.archive) as output:
            self.assertEqual(output["spvn_results_0/test_Spvn.dat"][()], 1)
        self.assertFalse((hydro/"test_Spvn.dat").exists())

    def test_hydro_without_photon_spectra_runs_again_for_photons(self):
        self.glauber()
        hydro = self.event/"hydro_results_0"
        self.write(f"EVENT_RESULTS_0/hydro_results_0/{driver.STAGE_COMPLETE}",
                   "")
        self.write("EVENT_RESULTS_0/hydro_results_0/surface.dat", "old surface")
        self.write("EVENT_RESULTS_0/hydro_results_0/music_input", "music input")
        self.assert_exit(self.submit(photons=True), 0)
        self.assertEqual((hydro/"surface.dat").read_text(), "surface")
        with h5py.File(self.archive) as output:
            self.assertEqual(output["spvn_results_0/test_Spvn.dat"][()], 1)

    def test_legacy_photon_results_are_packaged(self):
        self.glauber()
        self.executable("MUSIC/MUSIChydro", "exit 9")
        raw = "EVENT_RESULTS_0/spvn_results_0"
        for name in driver.REQUIRED_ANALYSIS_FILES:
            self.write(f"{raw}/{name}", "1 2\n")
        self.write("EVENT_RESULTS_0/photon_results_0/old_Spvn.dat", "2\n")
        self.assert_exit(self.submit(photons=True), 0)
        with h5py.File(self.archive) as output:
            self.assertEqual(output["spvn_results_0/old_Spvn.dat"][()], 2)
        self.assertFalse((self.event/"photon_results_0").exists())

    def test_raw_analysis_is_packaged_without_rerunning_stages(self):
        raw = "EVENT_RESULTS_0/spvn_results_0"
        for name in driver.REQUIRED_ANALYSIS_FILES:
            self.write(f"{raw}/{name}", "1 2\n")
        self.write(self.archive.relative_to(self.job), "interrupted HDF5")
        self.assert_exit(self.submit(), 0)
        self.assertFalse((self.job / raw).exists())
        with h5py.File(self.archive) as output:
            self.assertEqual(set(output["spvn_results_0"]),
                             set(driver.REQUIRED_ANALYSIS_FILES))

    def test_packaging_failure_keeps_raw_outputs_for_retry(self):
        raw = "EVENT_RESULTS_0/spvn_results_0"
        for name in driver.REQUIRED_ANALYSIS_FILES:
            self.write(f"{raw}/{name}", "1 2\n")
        aux = "EVENT_RESULTS_0/hydro_results_0/global_conservation_laws.dat"
        self.write(aux, "bad numeric data")
        self.assert_exit(self.submit(), 73)
        self.assertTrue((self.job / aux).is_file())
        self.assertTrue((self.job / raw).is_dir())
        self.assertFalse(self.archive.exists())
        self.assertFalse(self.archive.with_suffix(".h5.tmp").exists())
        self.write(aux, "3 4\n")
        self.assert_exit(self.submit(), 0)
        with h5py.File(self.archive) as output:
            self.assertIn(Path(aux).name, output["spvn_results_0"])

    def test_hydro_completion_uses_exit_status_or_a_saved_marker(self):
        hydro = self.job / "MUSIC/hydro_results"
        self.write("MUSIC/hydro_results/surface.dat", "surface")
        self.write("MUSIC/hydro_results/music_input", "music input")
        self.assertTrue(driver.hydro_finished(hydro, exit_status=0))
        self.assertFalse(driver.hydro_finished(hydro))
        self.assertFalse(driver.hydro_finished(hydro, exit_status=9))

        (hydro / driver.STAGE_COMPLETE).touch()
        self.assertTrue(driver.hydro_finished(hydro))
        self.assertFalse(driver.hydro_finished(hydro, exit_status=9))
        (hydro / "music_input").unlink()
        self.assertFalse(driver.hydro_finished(hydro))
        self.assertFalse(driver.hydro_finished(hydro, exit_status=0))

    def test_missing_surface_fails_event_without_traceback(self):
        self.glauber()
        self.executable("MUSIC/MUSIChydro", """
printf 'start time' > music_input
echo 'MUSIC run is Finished.'
""")
        result = self.submit()
        self.assert_exit(result, 73)
        self.assertNotIn("Traceback", result.stderr)

    def test_debug_hydro_preserves_executable_failure_through_tee(self):
        self.glauber()
        hydro = self.job / "MUSIC/MUSIChydro"
        with hydro.open("a") as script:
            script.write("echo 'MUSIC run is Finished.'\nexit 9\n")
        self.assert_exit(self.submit(), 73)
        self.assertFalse((self.event / "hydro_results_0").exists())
        self.assertFalse(self.archive.exists())

    def test_polarization_failure_leaves_no_cached_spin_results(self):
        self.glauber()
        spin = "Trasport_ev_2/iSS/iSS.e"
        generate_jobs.generate_script_spinPol(str(self.job), 2, "")
        self.executable(spin, "echo 1 > results/Smu_y_test.dat\nexit 9")
        self.assert_exit(self.submit(polarization=True), 73)
        self.assertFalse((self.event / "spin_results_0").exists())
        self.executable(spin, "echo 1 > results/Smu_y_test.dat")
        self.assert_exit(self.submit(polarization=True), 0)
        with h5py.File(self.archive) as output:
            self.assertEqual(output["spvn_results_0/Smu_y_test.dat"][()], 1)

    def test_gzip_sampling_and_hbt_workers_use_the_event_rapidity_shift(self):
        self.glauber()
        self.write("hadronic_afterburner_toolkit/parameters.dat", "read_in_mode = 10\nanalyze_HBT = 1\n")
        self.analysis(gzip_output=True, expected="10111011")
        generate_jobs.generate_script_afterburner(str(self.job), True, 2, "",
                                                  gzip_output=True)
        generate_jobs.generate_script_analyze_spvn(str(self.job), "")
        for worker in range(2):
            self.executable(f"Trasport_ev_{worker}/iSS/iSS.e", """
if [ ! -e first_sample.gz ]; then
    printf 10 | gzip -c > particle_samples.gz
    ln particle_samples.gz first_sample.gz
else
    printf 11 | gzip -c > particle_samples.gz
fi
""")
            self.executable(
                f"Trasport_ev_{worker}/hadronic_afterburner_toolkit/"
                "hadronic_afterburner_tools.e", """
test "$(cat rapidity_shift.dat)" = 0.25 || exit 9
test results/particle_samples.gz -ef ../iSS/first_sample.gz || exit 9
test "$(gzip -cd results/particle_samples.gz)" = 1011 || exit 9
echo 1 > results/HBT_test.dat
""")
        self.assert_exit(self.submit(), 0)
        self.assertEqual(gzip.decompress((self.event / "particle_list_0.gz").read_bytes()),
                         b"10111011")
        with h5py.File(self.archive) as output:
            self.assertIn("HBT_test.dat", output["spvn_results_0"])

    def hbt_workers(self, values):
        """HBT stubs whose output is value + 100 times the event ID."""
        for worker, value in enumerate(values):
            self.executable(
                f"Trasport_ev_{worker}/hadronic_afterburner_toolkit/"
                "hadronic_afterburner_tools.e", f"""
event=$(sed 's/[^0-9]//g' ../hydro_event/music_input)
value=$(({value} + 100*event))
printf '# q same\\n0.5 %s\\n1.5 %s\\n' $value $((2*value)) > results/HBT_test.dat
""")

    def hbt_dataset(self, event):
        filename = self.job / f"EVENT_RESULTS_{event}/spvn_results_{event}.h5"
        with h5py.File(filename) as output:
            dataset = output[f"spvn_results_{event}/HBT_test.dat"]
            return dataset[:].tolist(), dataset.attrs["header"]

    def set_up_hbt(self):
        self.write("3dMCGlauber/input", "seed  5\n")
        self.glauber()
        # Let MUSIC label its output by a running event number.
        self.executable("MUSIC/MUSIChydro", """
count=$(cat ../hydro_count 2>/dev/null || echo 0)
echo $((count + 1)) > ../hydro_count
printf 'surface' > surface.dat
printf "event $count" > music_input
""")
        self.write("hadronic_afterburner_toolkit/parameters.dat",
                   "read_in_mode = 9\nanalyze_HBT = 1\n")
        generate_jobs.generate_script_afterburner(str(self.job), True, 1, "")
        # The spin worker folder does not take part in the HBT average.
        self.write("Trasport_ev_2/transport_results/HBT_test.dat", "9 9\n9 9\n")
        self.hbt_workers((1, 4))

    def test_hbt_output_is_averaged_over_workers_and_archived(self):
        self.set_up_hbt()
        self.assert_exit(self.submit(), 0)
        values, header = self.hbt_dataset(0)
        self.assertEqual(values, [[0.5, 2.5], [1.5, 5.0]])
        self.assertEqual(header, b"# q same\n")
        self.assertFalse((self.event / "HBT_results_0").exists())

    def test_retried_analysis_uses_the_hbt_results_of_its_event(self):
        self.set_up_hbt()
        self.analysis('if [ ! -e ../failed_once ]; then '
                      'touch ../failed_once; exit 9; fi')
        self.assert_exit(self.submit(n_hydro=2), 73)
        self.assertFalse(self.archive.exists())
        self.assertEqual(self.hbt_dataset(1)[0], [[0.5, 102.5], [1.5, 205.0]])
        for worker in range(2):
            self.executable(f"Trasport_ev_{worker}/iSS/iSS.e", "exit 9")
        result = self.submit(n_hydro=2)
        self.assert_exit(result, 0)
        self.assertIn("Reusing afterburner results", result.stdout)
        self.assertEqual(self.hbt_dataset(0)[0], [[0.5, 2.5], [1.5, 5.0]])

    def test_reused_samples_without_hbt_results_rerun_transport(self):
        self.set_up_hbt()
        self.analysis(status=9)
        self.assert_exit(self.submit(), 73)
        for name in ("particle_list_0.bin.complete", f"HBT_results_0/{driver.STAGE_COMPLETE}"):
            self.assertTrue((self.event / name).is_file())
        shutil.rmtree(self.event / "HBT_results_0")
        self.analysis()
        self.hbt_workers((3, 5))
        self.assert_exit(self.submit(), 0)
        self.assertEqual(self.hbt_dataset(0)[0], [[0.5, 4.0], [1.5, 8.0]])

    def test_inconsistent_hbt_output_fails_the_event(self):
        self.set_up_hbt()
        for body in ("echo 1 2 > results/HBT_test.dat",
                     "echo 1 2 > results/HBT_other.dat", "true"):
            with self.subTest(body=body):
                self.executable("Trasport_ev_1/hadronic_afterburner_toolkit/"
                                "hadronic_afterburner_tools.e", body)
                self.assert_exit(self.submit(), 73)
                self.assertFalse((self.event / "particle_list_0.bin").exists())
                self.assertFalse((self.event / "HBT_results_0").exists())
        self.hbt_workers((1, 4))
        self.assert_exit(self.submit(), 0)

    def test_legacy_checkpoint_ignores_input_links(self):
        name = "EVENT_RESULTS_0/photon_results_0/evolution_all_xyeta.dat"
        self.write("EVENT_RESULTS_0/photon_results_0/test_Spvn.dat", "1\n")
        (self.job / name).symlink_to("/old-worker/evolution_all_xyeta.dat")
        checkpoint = self.job / "EVENT_RESULTS_0.tar.gz"
        with tarfile.open(checkpoint, "w:gz") as archive:
            archive.add(self.event, arcname=self.event.name)
        shutil.rmtree(self.event)
        with working_directory(self.job):
            driver.restore_checkpoint(checkpoint, self.event.name, "0")
        self.assertFalse((self.job / name).is_symlink())
        self.assertTrue((self.job /
                         "EVENT_RESULTS_0/photon_results_0/test_Spvn.dat").is_file())

    def test_damaged_checkpoint_is_set_aside_and_the_event_runs(self):
        self.write("EVENT_RESULTS_0/data", os.urandom(200000).hex())
        checkpoint = self.job / "EVENT_RESULTS_0.tar.gz"
        with tarfile.open(checkpoint, "w:gz") as archive:
            archive.add(self.event, arcname=self.event.name)
        complete = checkpoint.read_bytes()
        shutil.rmtree(self.event)
        self.glauber()
        flipped = bytearray(complete)
        flipped[len(flipped)//2:len(flipped)//2 + 2000] = bytes(2000)
        other = self.job / "other.tar.gz"
        with tarfile.open(other, "w:gz") as archive:
            archive.add(self.job / "MUSIC", arcname="MUSIC")
        for content in (b"", b"not an archive", complete[:len(complete)//2],
                        bytes(flipped), other.read_bytes()):
            with self.subTest(size=len(content)):
                checkpoint.write_bytes(content)
                result = self.submit()
                self.assert_exit(result, 0)
                self.assertIn("is damaged", result.stdout)
                self.assertTrue(self.archive.is_file())
                self.assertFalse((self.event / "data").exists())
                self.assertFalse(checkpoint.exists())
                damaged = self.job / "damaged_EVENT_RESULTS_0.tar.gz"
                self.assertEqual(damaged.read_bytes(), content)
                self.assertFalse(list(self.job.glob(".restore-*")))
                shutil.rmtree(self.event)

    def test_checkpoint_survives_other_restore_errors(self):
        self.write("EVENT_RESULTS_0/data", "x")
        checkpoint = self.job / "EVENT_RESULTS_0.tar.gz"
        with tarfile.open(checkpoint, "w:gz") as archive:
            archive.add(self.event, arcname=self.event.name)
        self.write("EVENT_RESULTS_0/data", "partly restored")
        self.write("EVENT_RESULTS_0/stale", "x")
        with working_directory(self.job):
            with patch.object(tarfile.TarFile, "extractall",
                              side_effect=OSError("No space left on device")):
                with self.assertRaises(OSError):
                    driver.restore_checkpoint(checkpoint.name, self.event.name, "0")
            self.assertTrue(checkpoint.is_file())
            driver.restore_checkpoint(checkpoint.name, self.event.name, "0")
        self.assertEqual([f.name for f in self.event.iterdir()], ["data"])
        self.assertEqual((self.event / "data").read_text(), "x")
        self.assertFalse(checkpoint.exists())

    def test_glauber_charge_distribution_is_archived(self):
        self.glauber()
        self.write("3dMCGlauber/nQ_etas_distribution_stale.dat", "9 9\n")
        executable = self.job / "3dMCGlauber/3dMCGlb.e"
        self.executable("3dMCGlauber/3dMCGlb.e", executable.read_text()
                        + "echo 7 8 > nQ_etas_distribution_N_72.dat")
        self.assert_exit(self.submit(), 0)
        with h5py.File(self.archive) as output:
            names = [n for n in output["spvn_results_0"] if n.startswith("nQ_")]
            self.assertEqual(names, ["nQ_etas_distribution_N_72.dat"])
        self.assertFalse(list((self.job / "3dMCGlauber").glob("nQ_*")))

    def test_event_averaged_sources_loop_through_centrality_classes(self):
        self.write(
            "3dMCGlauber/input",
            "seed 5\nevent_averaged_source 1\naveraged_source_nev 25\n"
            "averaged_source_file avg.dat\n")
        self.executable(
            "3dMCGlauber/3dMCGlb.e", """
echo "$@" >> ../glauber_calls.txt
printf 'source %s' "$3" > avg.dat
printf '# event_id Npart\n0 10\n1 12\n' > events_summary.dat
printf '0.25\n' > rapidity_shift.dat
""")
        self.executable(
            "MUSIC/MUSIChydro", """
test -s initial/event_averaged_source.dat || exit 9
printf 'surface' > surface.dat
printf 'start time' > music_input
""")
        # Job 2 of a campaign with two events per job: class 10-20%
        self.assert_exit(self.submit(first_event=4, n_hydro=2), 0)
        calls = (self.job/"glauber_calls.txt").read_text().splitlines()
        self.assertEqual(
            [call.split()[:2] + call.split()[3:] for call in calls],
            [["25", "input", "cenMin=10", "cenMax=20"]]*2)
        self.assertNotEqual(calls[0].split()[2], calls[1].split()[2])
        for event in (4, 5):
            folder = self.job/f"EVENT_RESULTS_{event}"
            with h5py.File(folder/f"spvn_results_{event}.h5") as output:
                group = output[f"spvn_results_{event}"]
                self.assertEqual(group.attrs["centrality"], b"10-20")
                self.assertEqual(group.attrs["centrality_min"], 10)
                self.assertEqual(group.attrs["centrality_max"], 20)
                self.assertEqual(group.attrs["n_averaged_events"], 25)
                self.assertEqual(
                    group[f"averaged_events_summary_{event}.dat"][:].tolist(),
                    [[0, 10], [1, 12]])
            self.assertFalse(
                (folder/f"event_averaged_source_{event}.dat").exists())
            self.assertFalse((folder/f"centrality_{event}.dat").exists())
            # submit() saves the hydro results, and the source with them
            self.assertTrue((folder/f"hydro_results_{event}/"
                             f"event_averaged_source_{event}.dat").is_file())
        self.assertEqual([
            driver.averaged_source_centrality(10*job, 10) for job in range(12)
        ], [(0, 5), (5, 10), (10, 20), (20, 30), (30, 40), (40, 50), (50, 60),
            (60, 70), (70, 80), (80, 90), (0, 5), (5, 10)])

    def test_centrality_bins_replace_the_default_classes(self):
        settings = "seed 5\nevent_averaged_source 1\naveraged_source_nev 25\n"
        self.write("3dMCGlauber/input", settings)
        self.executable(
            "3dMCGlauber/3dMCGlb.e", """
echo "$@" >> ../glauber_calls.txt
printf 'source' > event_averaged_source.dat
printf '# event_id Npart\n0 10\n1 12\n' > events_summary.dat
printf '0.25\n' > rapidity_shift.dat
""")
        self.executable(
            "MUSIC/MUSIChydro", """
test -s initial/event_averaged_source.dat || exit 9
printf 'surface' > surface.dat
printf 'start time' > music_input
""")
        # Two classes: job 3 uses the second one
        for pipeline in (False, True):
            shutil.rmtree(self.job/"EVENT_RESULTS_3", ignore_errors=True)
            self.assert_exit(
                self.submit(first_event=3,
                            centrality_bins=[[0, 2.5], [2.5, 40]],
                            pipeline=pipeline), 0)
            call = (self.job/"glauber_calls.txt").read_text().splitlines()[-1]
            self.assertEqual(call.split()[3:], ["cenMin=2.5", "cenMax=40"])
            with h5py.File(
                    self.job/"EVENT_RESULTS_3/spvn_results_3.h5") as output:
                self.assertEqual(output["spvn_results_3"].attrs["centrality"],
                                 b"2.5-40")

        # The bins may overlap
        bins = ((0, 20), (20, 40), (0, 5), (5, 10))
        self.assertEqual([
            driver.averaged_source_centrality(job, 1, bins)
            for job in range(5)
        ], [(0, 20), (20, 40), (0, 5), (5, 10), (0, 20)])
        self.assert_exit(self.submit(first_event=2, centrality_bins=bins), 0)
        call = (self.job/"glauber_calls.txt").read_text().splitlines()[-1]
        self.assertEqual(call.split()[3:], ["cenMin=0", "cenMax=5"])

        # Bad lists, and runs without averaged sources, stop before any event
        for bad in ([10, 5], [5, 5], [0, 101], [-5, 10], [0, float("nan")],
                    [float("nan"), 10]):
            result = self.submit(first_event=8,
                                 centrality_bins=[[0, 10], bad])
            self.assert_exit(result, 2)
            self.assertIn("0 <= cenMin < cenMax <= 100", result.stderr)
        self.assert_exit(
            self.submit(first_event=8, database="fixCentrality",
                        centrality_bins=[[0, 10]]), 2)
        self.write("3dMCGlauber/input", "seed 5\n")
        self.assert_exit(
            self.submit(first_event=8, centrality_bins=[[0, 10]]), 2)
        self.assertFalse((self.job/"EVENT_RESULTS_8").exists())

    def test_single_glauber_events_record_their_centrality(self):
        self.glauber()
        self.assert_exit(self.submit(first_event=1), 0)
        with h5py.File(self.job/"EVENT_RESULTS_1/spvn_results_1.h5") as output:
            attributes = output["spvn_results_1"].attrs
            self.assertEqual(attributes["centrality"], b"90-91")
            self.assertNotIn("n_averaged_events", attributes)

    def test_osg_wrapper_restages_checkpoint_after_restart(self):
        self.write("checkpoint/EVENT_RESULTS_3.tar.gz", "checkpoint fixture")
        self.write("playground/event_0/submit_job.script",
                   'test -f EVENT_RESULTS_3.tar.gz || exit 9\nexit 85\n')
        generate_submission_script.write_job_running_script(self.job, False)
        wrapper = self.job / "run_singularity.sh"
        wrapper.write_text(wrapper.read_text().replace(
            "/opt/iEBE-MUSIC/generate_jobs.py", "true"))
        result = subprocess.run(
            ["bash", str(wrapper), "params.py", "3", "1", "2", "17"],
            cwd=self.job, text=True, capture_output=True, check=False)
        self.assert_exit(result, 85)
        path = self.job / "checkpoint/EVENT_RESULTS_3.tar.gz"
        self.assertEqual(path.read_text(), "checkpoint fixture")

    def timed_stubs(self, hydro_seconds, transport_seconds):
        """Stubs that log their run times and pass the Glauber seed along.

        The seed reaches the strings, the surface and the samples, and also
        the rapidity shift. The analysis fails unless the staged shift
        belongs to the event that produced the samples.
        """
        log = self.job/"timeline.txt"
        now = "$(python3 -c 'import time; print(time.time())')"
        self.write("3dMCGlauber/input", "seed 5\n")
        self.write("hadronic_afterburner_toolkit/parameters.dat",
                   "readRapidityShiftFromFile = 1\n")
        self.executable(
            "3dMCGlauber/3dMCGlb.e", """
printf '%s' "$3" > strings_event_0.dat
printf '3 4\n' > spectators_event_0.dat
printf '5 6\n' > binaryCollisions_event_0.dat
printf '%s' "$3" > rapidity_shift.dat
echo "$4" >> ../centrality_cuts.txt
""")
        self.executable(
            "MUSIC/MUSIChydro", f"""
echo "hydro_start {now}" >> {log}
sleep {hydro_seconds}
cp initial/strings.dat surface.dat
printf 'start time' > music_input
echo "hydro_end {now}" >> {log}
""")
        for worker in range(2):
            self.executable(
                f"Trasport_ev_{worker}/iSS/iSS.e", f"""
echo "iss_start {now}" >> {log}
sleep {transport_seconds}
printf '%s' "$(cat results/surface.dat)" > particle_samples.bin
echo "iss_end {now}" >> {log}
""")
        outputs = "\n".join(f"printf '# units\\n1 2\\n' > results/{name}"
                            for name in driver.REQUIRED_ANALYSIS_FILES)
        self.executable(
            "hadronic_afterburner_toolkit/hadronic_afterburner_tools.e",
            'shift="$(cat rapidity_shift.dat)"\n'
            'test "$(cat results/particle_list.bin)" = "$shift$shift" || exit 8\n'
            + outputs)
        return log

    @staticmethod
    def intervals(log, stage):
        times = [line.split() for line in log.read_text().splitlines()]
        starts = [float(t) for name, t in times if name == f"{stage}_start"]
        ends = [float(t) for name, t in times if name == f"{stage}_end"]
        return list(zip(starts, ends))

    def pipeline_parameters(self, n_hydro, check_point):
        return dict(initial_condition="self",
                    initial_type="3DMCGlauber_dynamical",
                    n_hydro=n_hydro,
                    hydro_id0=0,
                    n_transport=2,
                    num_threads=2,
                    save_ipglasma=False,
                    save_kompost=False,
                    save_hydro=True,
                    save_transport=True,
                    compute_polarization=False,
                    compute_photons=False,
                    seed_add=0,
                    check_point_flag=check_point,
                    afterburner_type="decay",
                    kompost_filename="ekt",
                    pipeline_hydro=True)

    def test_pipelined_hydro_overlaps_transport_with_serial_results(self):
        samples, cuts = {}, {}
        for pipeline in (False, True):
            for folder in self.job.glob("EVENT_RESULTS_*"):
                shutil.rmtree(folder)
            log = self.timed_stubs(0.5, 0.5)
            log.unlink(missing_ok=True)
            (self.job/"centrality_cuts.txt").unlink(missing_ok=True)
            self.assert_exit(self.submit(n_hydro=3, pipeline=pipeline), 0)
            cuts[pipeline] = (self.job
                              /"centrality_cuts.txt").read_text().split()
            samples[pipeline] = [
                (self.job/f"EVENT_RESULTS_{event}/particle_list_{event}.bin"
                ).read_bytes() for event in range(3)
            ]
            transport = self.intervals(log, "iss")
            overlapping = [
                any(h0 < t1 and t0 < h1
                    for t0, t1 in transport)
                for h0, h1 in self.intervals(log, "hydro")
            ]
            # The hydro of every event after the first runs during transport.
            self.assertEqual(overlapping, [False, pipeline, pipeline])
        # The stand-in ignores the centrality cut, so the samples follow the
        # seeds, which do not depend on the mode or the execution order.
        self.assertEqual(samples[False], samples[True])
        self.assertEqual(len(set(samples[True])), 3)
        # Sequential jobs alternate central and peripheral events; pipelined
        # jobs step through adjacent 1% bins.
        self.assertEqual(cuts[False],
                         ["cenMin=0.0", "cenMin=90.0", "cenMin=10.0"])
        self.assertEqual(cuts[True], ["cenMin=0.0", "cenMin=1.0", "cenMin=2.0"])

    def test_centrality_mappings_cover_every_bin_once_per_hundred_events(self):

        def original(event_id):
            event_id = event_id % 100
            b = event_id % 10
            a = int((event_id - b)/10)
            if (b % 2) == 0:
                return b/2*10 + a
            return (9 - (b - 1)/2)*10 + a

        ids = range(300)
        alternating = [driver.mapEventIdToCentrality(i) for i in ids]
        packed = [driver.mapEventIdToCentrality(i, True) for i in ids]
        self.assertEqual(alternating, [original(i) for i in ids])
        for mapping in (alternating, packed):
            for start in range(0, 300, 100):
                self.assertEqual(sorted(mapping[start:start + 100]),
                                 list(map(float, range(100))))
        # Blocks of ten consecutive events fill one decile in adjacent bins,
        # and successive blocks alternate central and peripheral deciles.
        self.assertEqual(packed[:10], list(map(float, range(10))))
        self.assertEqual(
            [packed[i] for i in range(0, 100, 10)],
            [0.0, 90.0, 10.0, 80.0, 20.0, 70.0, 30.0, 60.0, 40.0, 50.0])
        for start in range(0, 300, 10):
            block = packed[start:start + 10]
            self.assertEqual(block, [block[0] + i for i in range(10)])

    def test_checkpoint_stops_the_lookahead_hydro(self):
        log = self.timed_stubs(2.0, 0.1)
        real_checkpoint = driver.checkPoint

        def checkpoint_during_next_hydro(*args):
            time.sleep(0.5)
            real_checkpoint(*args)

        clock = iter([0.0] + [1e6]*100)
        try:
            with working_directory(self.job), \
                    patch.object(driver, "checkPoint",
                                 checkpoint_during_next_hydro), \
                    patch.object(driver.time, "time", lambda: next(clock)), \
                    self.assertRaises(SystemExit) as stop:
                start = time.monotonic()
                driver.main(self.pipeline_parameters(2, True))
            elapsed = time.monotonic() - start
        finally:
            driver._stop_producer.clear()
        self.assertEqual(stop.exception.code, 85)
        # The exit came before the second hydro (2 s) could have finished.
        self.assertLess(elapsed, 3.5)
        self.assertTrue((self.job/"EVENT_RESULTS_0.tar.gz").is_file())
        self.assertTrue((self.job/"EVENT_RESULTS_1/strings_1.dat").is_file())
        self.assertFalse((self.job/"EVENT_RESULTS_1/hydro_results_1").exists())
        time.sleep(2.5)
        self.assertEqual(len(self.intervals(log, "hydro")), 1)
        self.assertEqual(log.read_text().count("hydro_start"), 2)

        # The restart reuses event 1's initial state and finishes both events.
        with working_directory(self.job):
            driver.main(self.pipeline_parameters(2, False))
        for event in range(2):
            self.assertTrue(
                driver.packaged_event_is_good(
                    self.job/f"EVENT_RESULTS_{event}/spvn_results_{event}.h5",
                    f"spvn_results_{event}"))

    def test_sigterm_stops_the_lookahead_hydro(self):
        log = self.timed_stubs(2.0, 3.0)
        parameters = SimpleNamespace(control_dict=dict(
            save_ipglasma_results=False,
            save_kompost_results=False,
            save_hydro_surfaces=True,
            save_UrQMD_files=True,
            compute_polarization=False,
            compute_photon_emission=False),
                                     kompost_dict={})
        generate_jobs.generate_full_job_script("local",
                                               str(self.job),
                                               "self",
                                               "3DMCGlauber_dynamical",
                                               2,
                                               0,
                                               2,
                                               2,
                                               parameters,
                                               "decay",
                                               pipeline_hydro=True)
        self.assertIn(" --pipeline_hydro\n",
                      (self.job/"submit_job.script").read_text())
        job = subprocess.Popen(["bash", "submit_job.script"],
                               cwd=self.job,
                               stdout=subprocess.DEVNULL,
                               stderr=subprocess.DEVNULL)
        deadline = time.monotonic() + 10
        while log.read_text().count(
                "hydro_start") < 2 if log.exists() else True:
            self.assertLess(time.monotonic(), deadline)
            time.sleep(0.05)
        job.terminate()
        self.assertEqual(job.wait(timeout=10), 128 + signal.SIGTERM)
        time.sleep(2.5)
        self.assertEqual(log.read_text().count("hydro_end"), 1)
        self.assertFalse((self.job/"EVENT_RESULTS_1/hydro_results_1").exists())
