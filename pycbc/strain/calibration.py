# Copyright (C) 2018 Colm Talbot
#
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the
# Free Software Foundation; either version 3 of the License, or (at your
# option) any later version.
#
# This program is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General
# Public License for more details.
#
# You should have received a copy of the GNU General Public License along
# with this program; if not, write to the Free Software Foundation, Inc.,
# 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
"""Functions for adding calibration factors to waveform templates."""

from abc import ABCMeta, abstractmethod

import numpy as np
from scipy.interpolate import UnivariateSpline


class Recalibrate(metaclass=ABCMeta):
    name = None

    def __init__(self, ifo_name):
        self.ifo_name = ifo_name
        self.params = {}

    @abstractmethod
    def apply_calibration(self, strain):
        """
        Apply calibration model

        This method should be overwritten by subclasses

        Parameters
        ----------
        strain : FrequencySeries
            The strain to be recalibrated.

        Return
        ------
        strain_adjusted : FrequencySeries
            The recalibrated strain.

        """
        return

    def map_to_adjust(self, strain, prefix="recalib_", **params):
        """
        Map an input dictionary of sampling parameters to the
        adjust_strain function by filtering the dictionary for the
        calibration parameters, then calling adjust_strain.

        Parameters
        ----------
        strain : FrequencySeries
            The strain to be recalibrated.
        prefix: str
            Prefix for calibration parameter names
        params : dict
            Dictionary of sampling parameters which includes
            calibration parameters.
        Return
        ------
        strain_adjusted : FrequencySeries
            The recalibrated strain.

        """
        self._update_params(prefix, params)
        return self.apply_calibration(strain)

    def calibration_factor(self, frequencies):
        """
        The model's multiplicative correction at the given frequencies.

        Subclasses that support it override this; it lets a model that
        evaluates templates at arbitrary (e.g., relative-binning) frequencies
        apply the same correction as :py:meth:`apply_calibration`.

        Parameters
        ----------
        frequencies : numpy.ndarray
            The frequencies, in Hz.

        Return
        ------
        numpy.ndarray
            The complex correction at each frequency.

        """
        raise NotImplementedError(
            f"{type(self).__name__} can't evaluate its correction at "
            "arbitrary frequencies"
        )

    def map_to_factor(self, frequencies, prefix="recalib_", **params):
        """
        Like :py:meth:`map_to_adjust`, but returns the correction at the
        given frequencies instead of applying it to a frequency series.

        Parameters
        ----------
        frequencies : numpy.ndarray
            The frequencies, in Hz.
        prefix: str
            Prefix for calibration parameter names
        params : dict
            Dictionary of sampling parameters which includes
            calibration parameters.
        Return
        ------
        numpy.ndarray
            The complex correction at each frequency.

        """
        self._update_params(prefix, params)
        return self.calibration_factor(frequencies)

    def _update_params(self, prefix, params):
        self.params.update(
            {
                key[len(prefix) :]: params[key]
                for key in params
                if prefix in key and self.ifo_name in key
            }
        )

    @classmethod
    def from_config(cls, cp, ifo, section):
        """
        Read a config file to get calibration options and transfer
        functions which will be used to intialize the model.

        Parameters
        ----------
        cp : WorkflowConfigParser
            An open config file.
        ifo : string
            The detector (H1, L1) for which the calibration model will
            be loaded.
        section : string
            The section name in the config file from which to retrieve
            the calibration options.
        Return
        ------
        instance
            An instance of the class.

        """
        all_params = dict(cp.items(section))
        params = {
            key[len(ifo) + 1 :]: all_params[key]
            for key in all_params
            if ifo.lower() in key
        }
        model = params.pop("model")
        params["ifo_name"] = ifo.lower()

        return all_models[model](**params)


class CubicSpline(Recalibrate):
    name = "cubic_spline"

    def __init__(self, minimum_frequency, maximum_frequency, n_points, ifo_name):
        """
        Cubic spline recalibration

        see https://dcc.ligo.org/LIGO-T1400682/public

        This assumes the spline points follow
        np.logspace(np.log(minimum_frequency), np.log(maximum_frequency),
                    n_points)

        Parameters
        ----------
        minimum_frequency: float
            minimum frequency of spline points
        maximum_frequency: float
            maximum frequency of spline points
        n_points: int
            number of spline points

        """
        Recalibrate.__init__(self, ifo_name=ifo_name)
        minimum_frequency = float(minimum_frequency)
        maximum_frequency = float(maximum_frequency)
        n_points = int(n_points)
        if n_points < 4:
            raise ValueError("Use at least 4 spline points for calibration model")
        self.n_points = n_points
        self.spline_points = np.logspace(
            np.log10(minimum_frequency), np.log10(maximum_frequency), n_points
        )

    def apply_calibration(self, strain):
        """
        Apply calibration model

        This applies cubic spline calibration to the strain.

        Parameters
        ----------
        strain : FrequencySeries
            The strain to be recalibrated.

        Return
        ------
        strain_adjusted : FrequencySeries
            The recalibrated strain.

        """
        return strain * self.calibration_factor(strain.sample_frequencies.numpy())

    def calibration_factor(self, frequencies):
        """
        The cubic-spline correction at the given frequencies.

        Parameters
        ----------
        frequencies : numpy.ndarray
            The frequencies, in Hz.

        Return
        ------
        numpy.ndarray
            The complex correction at each frequency.

        """
        amplitude_parameters = [
            self.params[f"amplitude_{self.ifo_name}_{ii}"]
            for ii in range(self.n_points)
        ]
        amplitude_spline = UnivariateSpline(self.spline_points, amplitude_parameters)
        delta_amplitude = amplitude_spline(frequencies)

        phase_parameters = [
            self.params[f"phase_{self.ifo_name}_{ii}"] for ii in range(self.n_points)
        ]
        phase_spline = UnivariateSpline(self.spline_points, phase_parameters)
        delta_phase = phase_spline(frequencies)

        return (
            (1.0 + delta_amplitude)
            * (2.0 + 1j * delta_phase)
            / (2.0 - 1j * delta_phase)
        )


all_models = {CubicSpline.name: CubicSpline}
