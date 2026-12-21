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

from pycbc.types import FrequencySeries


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
        self.params.update(
            {
                key[len(prefix) :]: params[key]
                for key in params
                if prefix in key and self.ifo_name in key
            }
        )

        return self.apply_calibration(strain)

    def map_to_adjust_all(self, strains, prefix="recalib_", **params):
        """
        :py:meth:`map_to_adjust` for several frequency series, e.g. the two
        polarizations of a template, so that a model can compute its
        correction once for all of them.

        Parameters
        ----------
        strains : list of FrequencySeries
            The strains to be recalibrated.
        prefix: str
            Prefix for calibration parameter names
        params : dict
            Dictionary of sampling parameters which includes
            calibration parameters.

        Return
        ------
        list of FrequencySeries
            The recalibrated strains, in the same order.
        """
        self.params.update(
            {
                key[len(prefix) :]: params[key]
                for key in params
                if prefix in key and self.ifo_name in key
            }
        )

        return self.apply_calibration_all(strains)

    def apply_calibration_all(self, strains):
        """
        :py:meth:`apply_calibration` for several frequency series. Models
        that can compute their correction once for series on the same
        frequency grid override this.

        Parameters
        ----------
        strains : list of FrequencySeries
            The strains to be recalibrated.

        Return
        ------
        list of FrequencySeries
            The recalibrated strains, in the same order.
        """
        return [self.apply_calibration(strain) for strain in strains]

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

    def apply_calibration_all(self, strains):
        """
        Apply the cubic-spline calibration to several frequency series.

        For series on the same frequency grid the splines are evaluated
        once, and only over the bins where any of the series is non-zero (a
        template is zero below its starting frequency and often above its
        end): where every series is zero the product is zero anyway. The
        frequencies are those of FrequencySeries.sample_frequencies,
        k * delta_f, without building that array.

        Parameters
        ----------
        strains : list of FrequencySeries
            The strains to be recalibrated.

        Return
        ------
        list of FrequencySeries
            The recalibrated strains, in the same order.
        """
        first = strains[0]
        if any(len(s) != len(first) or s.delta_f != first.delta_f for s in strains):
            return [self.apply_calibration_all([s])[0] for s in strains]
        nonzero = np.zeros(len(first), dtype=bool)
        for strain in strains:
            nonzero |= strain.numpy() != 0
        idx = np.flatnonzero(nonzero)
        k0, k1 = (idx[0], idx[-1] + 1) if len(idx) else (0, 0)
        frequencies = np.arange(k0, k1) * first.delta_f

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

        factor = (
            (1.0 + delta_amplitude)
            * (2.0 + 1j * delta_phase)
            / (2.0 - 1j * delta_phase)
        )
        out = []
        for strain in strains:
            # the product's type, as strain * factor gives (a real strain
            # becomes complex)
            dtype = np.result_type(strain.dtype, factor.dtype)
            data = strain.numpy().astype(dtype, copy=True)
            data[k0:k1] *= factor
            out.append(
                FrequencySeries(data, delta_f=strain.delta_f, epoch=strain.epoch)
            )
        return out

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
        return self.apply_calibration_all([strain])[0]


all_models = {CubicSpline.name: CubicSpline}
