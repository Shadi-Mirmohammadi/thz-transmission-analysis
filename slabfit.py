"""Bare slab: refractive index n(f), extinction kappa(f) and thickness from a CW-THz (photomixing) scan pair.

1. |t| = envelope of the sample scan / envelope of the air scan.
2. The spacing of the fringe maxima gives the optical thickness n*d.
3. A least-squares fit of the slab formula gives n(f), kappa(f) and the thickness d.

usage: python slabfit.py air.txt sample.txt thickness_guess_um fit.png
Writes fit.png and fit_dataset.csv (f_THz, eps_r, tan_delta).
"""
import argparse

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import uniform_filter1d
from scipy.optimize import least_squares
from scipy.signal import find_peaks

from thz_common import C, PLOT_STYLE, envelope, load_pair, slab_t


def transmission(air_path, sample_path):
    """Frequency (THz) and |t|. The outer 10 GHz are cut: the moving averages run off the scan there."""
    f, air, sample = load_pair(air_path, sample_path)
    T = envelope(sample) / envelope(air)
    inside = (f > f[0] + 0.01) & (f < f[-1] - 0.01)
    return f[inside], T[inside]


def fringe_spacing(f, T):
    """Median distance (THz) between neighbouring fringe maxima, c/(2*n*d)."""
    step = f[1] - f[0]
    smoothed = uniform_filter1d(T, round(0.008 / step))         # 8 GHz, so that noise is not counted
    peaks, _ = find_peaks(smoothed, distance=int(0.02 / step), prominence=0.03)
    if len(peaks) < 2:
        raise ValueError('fewer than two fringe maxima; for an absorbing slab use slab_drude_fit.py')
    return np.median(np.diff(f[peaks]))


def index(p, f):
    """n(f) and kappa(f) for the fit parameters p = [n0, n1, n2, k0, k1, d in mm]."""
    x = f - 0.6
    n = p[0] + p[1] * x + p[2] * x**2
    kappa = np.abs(p[3] + p[4] * x)             # kappa cannot be negative
    return n, kappa


def model(p, f):
    n, kappa = index(p, f)
    return np.abs(slab_t(f, n + 1j * kappa, p[5] * 1000))


def fit(f, T, n_guess, d_guess_um):
    d = d_guess_um / 1000
    start = [n_guess, 0, 0, 0.01, 0, d]
    lower = [1, -2, -5, 0, -0.5, 0.5 * d]
    upper = [6, 2, 5, 0.2, 0.5, 2 * d]
    return least_squares(lambda p: model(p, f) - T, start, bounds=(lower, upper))


def plot(f, T, p, eps, tand, path):
    plt.rcParams.update(PLOT_STYLE)
    fig, (top, middle, bottom) = plt.subplots(3, 1, figsize=(8, 7.5), sharex=True)
    top.plot(f, T, color='#0072B2', lw=1, label='envelope ratio')
    top.plot(f, model(p, f), color='#D55E00', lw=1.5, label='slab fit')
    top.set_ylabel('Transmission |t| (field)')
    top.legend(loc='lower right', bbox_to_anchor=(1, 1), ncol=2)
    middle.plot(f, eps, color='#222222')
    middle.set_ylabel("Permittivity ε'")
    bottom.plot(f, tand, color='#222222')
    bottom.set_ylabel('Loss tangent')
    bottom.set_xlabel('Frequency (THz)')
    fig.tight_layout()
    fig.savefig(path, dpi=110)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('air')
    ap.add_argument('sample')
    ap.add_argument('thickness_um', type=float)
    ap.add_argument('out')
    a = ap.parse_args()
    out = a.out.removesuffix('.png')

    f, T = transmission(a.air, a.sample)
    spacing = fringe_spacing(f, T)
    nd = C / (2 * spacing)
    print(f'fringe spacing {spacing * 1000:.1f} GHz -> n*d = {nd / 1000:.3f} mm; '
          f'with d = {a.thickness_um} um -> n = {nd / a.thickness_um:.3f}')

    result = fit(f, T, nd / a.thickness_um, a.thickness_um)
    p = result.x
    rms = np.sqrt(np.mean(result.fun**2))
    print(f'fit: n(f) = {p[0]:.4f} {p[1]:+.4f}*(f-0.6) {p[2]:+.4f}*(f-0.6)^2 ; '
          f'kappa = {p[3]:.4f} {p[4]:+.4f}*(f-0.6) ; d = {p[5] * 1000:.1f} um ; rms resid {rms:.4f}')

    n, kappa = index(p, f)
    eps = n**2 - kappa**2
    tand = 2 * n * kappa / eps
    alpha = 4 * np.pi * f * kappa / C * 1e4     # power absorption coefficient, 1/cm
    for x in (0.3, 0.4, 0.5, 0.6, 0.8, 1.0):
        if f[0] <= x <= f[-1]:
            i = np.argmin(np.abs(f - x))
            print(f'  {x:.1f} THz: n={n[i]:.3f} eps={eps[i]:.2f} tand={tand[i]:.4f} alpha={alpha[i]:.2f} /cm')

    np.savetxt(out + '_dataset.csv', np.c_[f, eps, tand], delimiter=',',
               header='f_THz,eps_r,tan_delta', comments='')
    plot(f, T, p, eps, tand, out + '.png')


if __name__ == '__main__':
    main()
