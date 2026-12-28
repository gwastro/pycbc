"""
Makes files which can be used as the fit_coeffs statistic.
These are not of any scientific use, but the code will accept them
and run properly
"""

import argparse
import os

import numpy as np

from pycbc.io.hdf import HFile

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--file-version",
    type=int,
    default=0,
    help="Stored as an attribute so that rewritten files differ from the "
    "previous version while the fit values stay the same",
)
args = parser.parse_args()

# Get number of templates from bank file
with HFile("template_bank.hdf", "r") as bankf:
    n_templates = bankf["mass1"].size

for ifo in ["H1", "L1", "V1"]:
    fname = f"{ifo}-fit_coeffs.hdf"
    # Write to a temporary file and move it into place, so that a running
    # PyCBC Live never reads a partially written file
    tmp_fname = f"{fname}.tmp"
    with HFile(tmp_fname, "w") as fits_f:
        fits_f.attrs["analysis_time"] = 430000
        fits_f.attrs["ifo"] = ifo
        fits_f.attrs["stat"] = f"{ifo}-fit_coeffs"
        fits_f.attrs["stat_threshold"] = 5
        fits_f.attrs["file_version"] = args.file_version

        fits_f["count_above_thresh"] = np.ones(n_templates) * 100
        fits_f["count_in_template"] = np.ones(n_templates) * 20000
        fits_f["fit_coeff"] = np.ones(n_templates) * 5.5
        fits_f["median_sigma"] = np.ones(n_templates) * 5800
        fits_f["template_id"] = np.arange(n_templates)
    os.replace(tmp_fname, fname)
