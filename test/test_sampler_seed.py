"""Sampler runs are reproducible from ``pycbc_inference --seed``.

Each sampler runs the analytic test_normal model twice with the same seed,
which must give identical samples, and once with another seed, which must
not.
"""

import importlib
import os
import subprocess
import sys
import tempfile
import unittest

import h5py
import numpy as np
from utils import simple_exit

TESTDIR = os.path.dirname(os.path.abspath(__file__))
PYCBC_INFERENCE = os.path.join(TESTDIR, "..", "bin", "inference", "pycbc_inference")

MODEL = """
[model]
name = test_normal

[variable_params]
x =
y =

[prior-x]
name = uniform
min-x = -5
max-x = 5

[prior-y]
name = uniform
min-y = -5
max-y = 5
"""

# For each sampler: the package it needs and small [sampler] options, so the
# runs are quick. "seeded": False marks a sampler with a random generator of
# its own that --seed does not seed yet; its runs are not repeatable, so it
# is skipped until that is fixed.
SAMPLERS = {
    "cpnest": {
        "package": "cpnest",
        "options": "nlive = 50\nmaxmcmc = 100\nnthreads = 1\nverbose = 0",
        # cpnest uses its own fixed seed; its runs also differ with that seed
        "seeded": False,
    },
    "dynesty": {"package": "dynesty", "options": "nlive = 50\ndlogz = 1.0"},
    "emcee": {"package": "emcee", "options": "nwalkers = 20\nniterations = 20"},
    "epsie": {
        "package": "epsie",
        "options": "nchains = 10\nntemps = 4\nniterations = 20\n"
        "[jump_proposal-x]\nname = normal\n[jump_proposal-y]\nname = normal",
        "seeded": False,
    },
    "eryn": {
        "package": "eryn",
        "options": "nwalkers = 20\nntemps = 2\nniterations = 20",
    },
    "multinest": {"package": "pymultinest", "options": "nlivepoints = 50"},
    "nautilus": {"package": "nautilus", "options": "nlive = 100", "seeded": False},
    "nessai": {"package": "nessai", "options": "nlive = 100", "seeded": False},
    "ptemcee": {
        "package": "ptemcee",
        "options": "nwalkers = 20\nntemps = 2\nniterations = 20",
    },
    "snowline": {
        "package": "snowline",
        "options": "num_gauss_samples = 100\nmin_ess = 100\nmax_improvement_loops = 1",
    },
    "ultranest": {"package": "ultranest", "options": "dlogz = 1.0"},
}


def installed(package):
    try:
        importlib.import_module(package)
        if package == "pymultinest":
            # Without the MultiNest library, pymultinest loads nothing on
            # macOS, so check that the library's run function is there
            return hasattr(importlib.import_module("pymultinest.run").lib, "run")
    # pymultinest calls sys.exit if it cannot load the MultiNest library
    except (ImportError, OSError, SystemExit):
        return False
    return True


def run_pycbc_inference(seed, config, nprocesses=1):
    """All the datasets in the samples group of a run's output file."""
    with tempfile.TemporaryDirectory() as tmpdir:
        config_file = os.path.join(tmpdir, "config.ini")
        with open(config_file, "w", encoding="utf-8") as fp:
            fp.write(config)
        output = os.path.join(tmpdir, "samples.hdf")
        subprocess.run(
            [
                sys.executable,
                PYCBC_INFERENCE,
                "--config-files",
                config_file,
                "--output-file",
                output,
                "--seed",
                str(seed),
                "--nprocesses",
                str(nprocesses),
            ],
            check=True,
            cwd=tmpdir,
        )
        samples = {}

        def add(key, item):
            if isinstance(item, h5py.Dataset):
                samples[key] = item[()]

        with h5py.File(output, "r") as fp:
            fp["samples"].visititems(add)
        return samples


def sampler_config(name):
    return f"{MODEL}\n[sampler]\nname = {name}\n{SAMPLERS[name]['options']}\n"


class TestSamplerSeed(unittest.TestCase):
    def assert_same_samples(self, first, second):
        self.assertEqual(sorted(first), sorted(second))
        for key in first:
            np.testing.assert_array_equal(first[key], second[key], err_msg=key)

    def check_sampler(self, name):
        settings = SAMPLERS[name]
        if not installed(settings["package"]):
            self.skipTest(f"{settings['package']} is not installed")
        if not settings.get("seeded", True):
            self.skipTest(f"--seed does not reach {name}'s random generator yet")
        config = sampler_config(name)
        first = run_pycbc_inference(10, config)
        self.assert_same_samples(first, run_pycbc_inference(10, config))
        other = run_pycbc_inference(11, config)
        self.assertFalse(np.array_equal(first["x"], other["x"]))

    def test_dynesty_queue_size_makes_runs_independent_of_processes(self):
        if not installed("dynesty"):
            self.skipTest("dynesty is not installed")
        config = sampler_config("dynesty") + "queue_size = 3\n"
        self.assert_same_samples(
            run_pycbc_inference(10, config),
            run_pycbc_inference(10, config, nprocesses=2),
        )


def make_test(name):
    def test(self):
        self.check_sampler(name)

    test.__name__ = f"test_{name}"
    return test


for _name in SAMPLERS:
    setattr(TestSamplerSeed, f"test_{_name}", make_test(_name))


suite = unittest.TestSuite()
suite.addTest(unittest.TestLoader().loadTestsFromTestCase(TestSamplerSeed))

if __name__ == "__main__":
    results = unittest.TextTestRunner(verbosity=2).run(suite)
    simple_exit(results)
