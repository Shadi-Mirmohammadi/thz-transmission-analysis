"""Reading scans, and the fringe height and phase on signals that are known by construction."""
import numpy as np
import pytest

from slab_drude_fit import measured
from thz_common import envelope, load, load_pair, outside

C = 299.792458                          # um*THz
F = np.arange(0.2, 1.0, 0.00004)        # THz
PATH = 600e3                            # um, path difference


def write(path, f, current):
    rows = [f'{1000 * x:.3f}\t{y:.6f}\r\n' for x, y in zip(f, current)]
    path.write_bytes(('Frequency (GHz)\tTHz Photocurrent (nA)\r\n' + ''.join(rows)).encode())
    return path


def test_load_sorts_a_scan_that_ran_from_high_to_low(tmp_path):
    path = write(tmp_path / 'down.txt', [0.30008, 0.30004, 0.3], [3.5, -1.25, 2.0])
    f, current = load(path)
    assert f == pytest.approx([0.3, 0.30004, 0.30008])
    assert current == pytest.approx([2.0, -1.25, 3.5])


def test_load_pair_keeps_the_common_range_on_the_air_frequencies(tmp_path):
    air = write(tmp_path / 'air.txt', np.linspace(0.2, 0.8, 7), np.ones(7))
    f_sample = np.linspace(0.75, 0.35, 5)
    sample = write(tmp_path / 'sample.txt', f_sample, 10 * f_sample)
    f, _, current = load_pair(air, sample)
    assert f == pytest.approx([0.4, 0.5, 0.6, 0.7])
    assert current == pytest.approx([4, 5, 6, 7])


def test_load_pair_refuses_scans_without_a_common_range(tmp_path):
    air = write(tmp_path / 'air.txt', [0.2, 0.3], [1, 1])
    sample = write(tmp_path / 'sample.txt', [0.5, 0.6], [1, 1])
    with pytest.raises(ValueError, match='no frequencies in common'):
        load_pair(air, sample)


def test_envelope_ratio_follows_a_known_fringe_height():
    """Air fringes 5 nA high; sample fringes whose height varies between 2 and 4 nA every 100 GHz."""
    height = 3 + np.cos(2 * np.pi * F / 0.1)
    air = 5 * np.cos(2 * np.pi * F * PATH / C)
    sample = height * np.cos(2 * np.pi * F * PATH / C + 0.7)
    ratio = envelope(sample) / envelope(air)
    inside = (F > 0.21) & (F < 0.99)
    assert ratio[inside] == pytest.approx(height[inside] / 5, rel=0.005)


def test_fringe_phase_measures_an_added_path(tmp_path):
    """100 um more path in the sample arm turns the phase by 2*pi*f*(100 um)/c and leaves |t| at 1."""
    air = write(tmp_path / 'air.txt', F, 5 * np.cos(2 * np.pi * F * PATH / C))
    sample = write(tmp_path / 'sample.txt', F, 5 * np.cos(2 * np.pi * F * (PATH + 100) / C))
    f, T, shift, _ = measured(air, sample)
    inside = (f > 0.22) & (f < 0.98)
    assert T[inside] == pytest.approx(1, abs=0.005)
    assert np.abs(shift) == pytest.approx(1, abs=0.01)          # steady, also at the ends of the scan
    assert np.unwrap(np.angle(shift[inside])) == pytest.approx(2 * np.pi * f[inside] * 100 / C, abs=0.02)


def test_outside_removes_the_listed_ranges():
    f = np.array([0.43, 0.45, 0.50, 0.55, 0.60])
    assert outside(f, '440-456,545-570').tolist() == [True, False, True, False, True]
    assert outside(f, '').all()


@pytest.mark.parametrize('start, step', [(200.02, 0.04), (200, 0.05), (200, 0.1)])      # GHz
def test_scans_on_different_frequencies(tmp_path, start, step):
    """The same fringes, read at other frequencies than in the air scan, must give |t| = 1."""
    def fringes(f):
        return 5 * np.cos(2 * np.pi * f * PATH / C)
    f_sample = np.arange(start, 1000, step) / 1000
    air = write(tmp_path / 'air.txt', F, fringes(F))
    f, T, shift, _ = measured(air, write(tmp_path / 'sample.txt', f_sample, fringes(f_sample)))
    inside = (f > 0.22) & (f < 0.98)
    assert T[inside] == pytest.approx(1, abs=0.01)
    assert np.angle(shift[inside]) == pytest.approx(0, abs=0.01)


@pytest.mark.filterwarnings('ignore:loadtxt')
def test_an_empty_scan_is_named(tmp_path):
    path = write(tmp_path / 'stopped.txt', [], [])
    with pytest.raises(ValueError, match='stopped.txt'):
        load(path)
