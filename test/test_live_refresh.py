"""
Tests for the statistic refresh threads used by PyCBC Live, and how failures
in them are handled
"""

import threading
import time

import h5py
import numpy as np
import pytest

from pycbc.events import stat
from pycbc.events.coinc import LiveCoincTimeslideBackgroundEstimator as Coincer
from pycbc.events.single import LiveSingle

LIVE_CLASSES = [LiveSingle, Coincer]


def write_fit_coeffs(path, ifo, coeff):
    """Write a minimal fit_coeffs file for three templates"""
    with h5py.File(path, "w") as fit_file:
        fit_file.attrs["stat"] = f"{ifo}-fit_coeffs"
        fit_file.attrs["stat_threshold"] = 6.0
        fit_file["template_id"] = np.arange(3)
        fit_file["fit_coeff"] = np.array([coeff, 4.0, 5.0])
        fit_file["count_above_thresh"] = np.ones(3)
        fit_file["count_in_template"] = np.ones(3)


class FailingStatistic:
    """
    Statistic whose file update always fails. Calls are counted on the class,
    as a failed update replaces the statistic with a copy of the previous one
    """

    calls = 0

    def check_update_files(self):
        FailingStatistic.calls += 1
        raise AttributeError("update failed")


def make_live_object(cls, stat_calculator, fail_on_thread_error):
    """
    Create a LiveSingle or Coincer with only the attributes used by the
    statistic refresh, avoiding the full constructor
    """
    obj = cls.__new__(cls)
    obj.ifo = "H1"
    obj.ifos = ["H1", "L1"]
    obj.stat_calculator = stat_calculator
    obj.stat_calculator_lock = threading.Lock()
    obj.statistic_refresh_rate = 0.01
    obj.time_stat_refreshed = 0
    obj.refresh_exception = None
    obj.fail_on_thread_error = fail_on_thread_error
    obj.stop_refresh = threading.Event()
    return obj


@pytest.fixture
def run_refresh():
    """
    Start refresh threads for live objects, and stop and join them when the
    test finishes so that no thread outlives its test
    """
    started = []

    def start(obj):
        thread = threading.Thread(target=obj.refresh_statistic, daemon=True)
        started.append((obj, thread))
        thread.start()
        return thread

    yield start

    for obj, thread in started:
        obj.stop_refresh_thread()
        thread.join(5)
        assert not thread.is_alive()


def call_analysis(obj):
    """Call the analysis method which checks the refresh thread"""
    if isinstance(obj, LiveSingle):
        return obj.check(None, None)
    return obj.add_singles({})


@pytest.fixture
def exp_fit_files(tmp_path):
    h1_file = tmp_path / "H1-fit_coeffs.hdf"
    l1_file = tmp_path / "L1-fit_coeffs.hdf"
    write_fit_coeffs(h1_file, "H1", 6.0)
    write_fit_coeffs(l1_file, "L1", 7.0)
    return h1_file, l1_file


def make_exp_fit(files):
    return stat.get_statistic("exp_fit")(
        "snr",
        files=[str(f) for f in files],
        ifos=["H1", "L1"],
        **dict.fromkeys(stat._allowed_statistic_features, False),
    )


def test_exp_fit_refresh_updates_fits(exp_fit_files):
    h1_file, l1_file = exp_fit_files
    calc = make_exp_fit(exp_fit_files)
    assert calc.alphamax == {"H1": 6.0, "L1": 7.0}

    write_fit_coeffs(h1_file, "H1", 9.0)
    write_fit_coeffs(l1_file, "L1", 8.0)
    calc.check_update_files()

    assert calc.alphamax == {"H1": 9.0, "L1": 8.0}
    assert calc.fits_by_tid["H1"]["smoothed_fit_coeff"][0] == 9.0
    assert calc.fits_by_tid["L1"]["smoothed_fit_coeff"][0] == 8.0


@pytest.mark.parametrize("cls", LIVE_CLASSES)
def test_refresh_failure_raised_with_fail_on_thread_error(cls, run_refresh):
    obj = make_live_object(cls, FailingStatistic(), fail_on_thread_error=True)
    thread = run_refresh(obj)
    thread.join(5)

    assert not thread.is_alive()
    with pytest.raises(RuntimeError, match="refresh thread failed") as err:
        call_analysis(obj)
    assert isinstance(err.value.__cause__, AttributeError)


@pytest.mark.parametrize("cls", LIVE_CLASSES)
def test_refresh_failure_retried_without_fail_on_thread_error(cls, run_refresh):
    FailingStatistic.calls = 0
    obj = make_live_object(cls, FailingStatistic(), fail_on_thread_error=False)
    thread = run_refresh(obj)

    # Each refresh cycle sleeps for at least one second
    deadline = time.time() + 10
    while FailingStatistic.calls < 2 and time.time() < deadline:
        time.sleep(0.1)

    assert thread.is_alive()
    assert FailingStatistic.calls >= 2
    assert obj.refresh_exception is None
    obj.check_refresh_thread()


@pytest.mark.parametrize("cls", LIVE_CLASSES)
def test_failed_update_restores_previous_statistic(cls, exp_fit_files, monkeypatch):
    h1_file, l1_file = exp_fit_files
    obj = make_live_object(cls, make_exp_fit(exp_fit_files), False)
    write_fit_coeffs(h1_file, "H1", 9.0)
    write_fit_coeffs(l1_file, "L1", 8.0)

    # Fail while loading L1, after the H1 update has been applied
    assign_fits = stat.ExpFitStatistic.assign_fits

    def fail_for_l1(self, ifo):
        if ifo == "L1":
            raise OSError("could not read file")
        return assign_fits(self, ifo)

    monkeypatch.setattr(stat.ExpFitStatistic, "assign_fits", fail_for_l1)
    with pytest.raises(OSError, match="could not read file"):
        obj.update_statistic()

    assert obj.stat_calculator.alphamax == {"H1": 6.0, "L1": 7.0}
    assert obj.stat_calculator.fits_by_tid["H1"]["smoothed_fit_coeff"][0] == 6.0

    # The next refresh succeeds once the file can be read
    monkeypatch.setattr(stat.ExpFitStatistic, "assign_fits", assign_fits)
    obj.update_statistic()
    assert obj.stat_calculator.alphamax == {"H1": 9.0, "L1": 8.0}
