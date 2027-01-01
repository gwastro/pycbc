"""Tests for registering waveform plugins."""
import unittest

import numpy

from pycbc.types import TimeSeries
from pycbc.waveform import (add_custom_waveform, add_length_estimator,
                            get_fd_waveform, get_td_waveform)
from pycbc.waveform.waveform import (cpu_fd, cpu_td,
                                     get_fd_waveform_from_td)


def _td_plugin(**params):
    """Damped sinusoid lasting about one second."""
    t = numpy.arange(0, 1, params['delta_t'])
    h = numpy.sin(2 * numpy.pi * 50 * t) * numpy.exp(-t)
    return (TimeSeries(h, delta_t=params['delta_t'], epoch=-1),
            TimeSeries(h, delta_t=params['delta_t'], epoch=-1))


def _length(**params):
    """Duration that grows as the starting frequency decreases."""
    return 20. / params['f_lower']


class TestTDPluginWithLength(unittest.TestCase):
    def test_td_plugin_keeps_td_function(self):
        name = 'test_td_plugin_with_length'
        add_custom_waveform(name, _td_plugin, 'time', force=True)
        add_length_estimator(name, _length)

        # the plugin's own function is still used in the time domain and
        # PyCBC provides the frequency domain from it
        self.assertIs(cpu_td[name], _td_plugin)
        self.assertIs(cpu_fd[name], get_fd_waveform_from_td)

        hp, _ = get_td_waveform(approximant=name, mass1=10, mass2=10,
                                delta_t=1. / 1024, f_lower=20)
        self.assertEqual(len(hp), 1024)
        fp, _ = get_fd_waveform(approximant=name, mass1=10, mass2=10,
                                delta_f=1. / 4, f_lower=20)
        self.assertAlmostEqual(fp.delta_f, 1. / 4)


if __name__ == '__main__':
    unittest.main()
