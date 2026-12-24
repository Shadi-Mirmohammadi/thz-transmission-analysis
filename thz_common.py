"""Functions shared by the scripts: read a CW-THz scan, get the fringe envelope, slab transmission.

Fields go as exp(-i*w*t), so the refractive index is N = n + i*kappa and kappa > 0 means loss.
"""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.signal import hilbert

C = 299.792458      # speed of light in um*THz, so 2*pi*f*d/C is a phase for f in THz and d in um

PLOT_STYLE = {'font.sans-serif': ['Arial', 'DejaVu Sans'], 'font.size': 11, 'axes.linewidth': 0.8,
              'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False}


def load(path):
    """Read an instrument text file: frequency in THz (increasing) and photocurrent in nA."""
    scan = np.loadtxt(path, skiprows=1, ndmin=2)
    if len(scan) < 2 or not np.isfinite(scan).all():
        raise ValueError(f'{path}: no scan, or values that are not numbers')
    f, order = np.unique(scan[:, 0], return_index=True)     # some scans run from high to low frequency
    return f / 1000, scan[order, 1]


def load_pair(air_path, sample_path):
    """Frequency (THz), air and sample photocurrent, all on the frequencies of the air scan."""
    f, air = load(air_path)
    f_sample, sample = load(sample_path)
    both = (f >= f_sample[0]) & (f <= f_sample[-1])
    if not both.any():
        raise ValueError('the air and sample scans have no frequencies in common')
    # A straight line between two points cuts the tops of the fringes: 3% at half a step of 0.04 GHz.
    return f[both], air[both], CubicSpline(f_sample, sample)(f[both])


def smooth(y, points=41):
    """Moving average. 41 points are 1.6 GHz, about three photocurrent fringes, at a 0.04 GHz step."""
    return np.convolve(y, np.ones(points) / points, 'same')


def analytic(y):
    """Complex form of the photocurrent fringes: magnitude = fringe height, angle = fringe phase."""
    return hilbert(y - smooth(y))


def envelope(y):
    """Height of the photocurrent fringes, which is proportional to the THz field."""
    return smooth(np.abs(analytic(y)))


def slab_t(f, N, d):
    """Field transmission of a slab in air, relative to the same length of air, with all echoes.

    f in THz, N = n + i*kappa, thickness d in um, normal incidence.
    """
    k0d = 2 * np.pi * f * d / C
    r = (N - 1) / (N + 1)
    p = np.exp(1j * N * k0d)                    # one pass through the slab
    return (1 - r**2) * p / (1 - r**2 * p**2) * np.exp(-1j * k0d)


def absorption(f, kappa):
    """Power absorption coefficient in 1/cm (f in THz)."""
    return 4 * np.pi * f * kappa / C * 1e4


def outside(f, ranges):
    """True where f (THz) lies outside every range of a text such as '440-456,545-570' (GHz)."""
    keep = np.ones(f.size, dtype=bool)
    for text in filter(None, ranges.split(',')):
        low, high = (float(v) / 1000 for v in text.split('-'))
        keep &= (f < low) | (f > high)
    return keep
