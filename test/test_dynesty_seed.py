"""dynesty runs are reproducible from ``pycbc_inference --seed``."""

import os
import subprocess
import sys
import tempfile
import unittest

import h5py
import numpy as np
from utils import simple_exit

try:
    from pycbc.inference.sampler.dynesty import DynestySampler
except ImportError:
    DynestySampler = None

TESTDIR = os.path.dirname(os.path.abspath(__file__))
PYCBC_INFERENCE = os.path.join(TESTDIR, "..", "bin", "inference", "pycbc_inference")

CONFIG = """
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

[sampler]
name = dynesty
nlive = 50
dlogz = 1.0
"""


def run_pycbc_inference(seed, config=CONFIG, nprocesses=1):
    """The samples of a run of the analytic test_normal model."""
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
        )
        with h5py.File(output, "r") as fp:
            return {key: fp["samples"][key][()] for key in fp["samples"]}


@unittest.skipIf(DynestySampler is None, "dynesty sampler not available")
class TestDynestySeed(unittest.TestCase):
    def assert_same_samples(self, first, second):
        self.assertEqual(sorted(first), sorted(second))
        for key in first:
            np.testing.assert_array_equal(first[key], second[key], err_msg=key)

    def test_same_seed_same_samples(self):
        self.assert_same_samples(run_pycbc_inference(10), run_pycbc_inference(10))

    def test_different_seed_different_samples(self):
        first, second = run_pycbc_inference(10), run_pycbc_inference(11)
        self.assertFalse(np.array_equal(first["x"], second["x"]))

    def test_queue_size_makes_runs_independent_of_processes(self):
        config = CONFIG + "queue_size = 3\n"
        self.assert_same_samples(
            run_pycbc_inference(10, config),
            run_pycbc_inference(10, config, nprocesses=2),
        )


suite = unittest.TestSuite()
suite.addTest(unittest.TestLoader().loadTestsFromTestCase(TestDynestySeed))

if __name__ == "__main__":
    results = unittest.TextTestRunner(verbosity=2).run(suite)
    simple_exit(results)
