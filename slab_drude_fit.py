"""Conductive slab: lattice permittivity and DC conductivity from a CW-THz (photomixing) scan pair,
using both the envelope (amplitude) and the phase of the photocurrent fringes.

Model: eps(f) = eps_L*(1 + i*tand_L) + i*sigma(f)/(w*eps0), sigma(f) = sigma0/(1 - i*w*tau)
  tau follows from the assumed mobility (tau = mu*m*/q); below 1 THz it hardly matters.
Outputs sigma0, eps_L, carrier density n = sigma0/(q*mu), kappa(f) and the power absorption
coefficient alpha(f) = 4*pi*f*kappa/c.

The sample must make the fringes closer together, as in our spectrometer. If the path drifted between
the two scans the phase is wrong; fix eps_L and fit the envelope only (--eps 10.7 --amp-only).

usage: python slab_drude_fit.py air.txt sample.txt thickness_um out_prefix
       [--band 0.22-0.95] [--exclude 440-456,545-570,742-762] [--mu 100] [--tand 0.009] [--snr 5]
       [--eps 10.7] [--amp-only]
Writes out_prefix_fit.npz, which plot_slab_fits.py reads.
"""
import argparse

import numpy as np
from scipy.optimize import least_squares

from thz_common import C, analytic, load_pair, outside, slab_t, smooth

EPS0 = 8.8541878e-12           # F/m
Q = 1.602177e-19               # C
MSTAR = 0.28 * 9.10938e-31     # electron effective mass of beta-Ga2O3, kg


def eps_complex(f, eps_l, sigma0, tand, tau):
    """Permittivity at f (THz): lattice with a fixed loss tangent plus Drude electrons (sigma0 in S/m)."""
    w = 2 * np.pi * f * 1e12
    sigma = sigma0 / (1 - 1j * w * tau)
    return eps_l * (1 + 1j * tand) + 1j * sigma / (w * EPS0)


def optical_constants(f, eps):
    """n, kappa and the power absorption coefficient alpha (1/cm)."""
    N = np.sqrt(eps)
    return N.real, N.imag, 4 * np.pi * f * N.imag / C * 1e4


def measured(air_path, sample_path):
    """Frequency, |t|, fringe phase shift (as a complex number of length 1) and sample envelope."""
    f, air, sample = load_pair(air_path, sample_path)
    z_air, z_sample = analytic(air), analytic(sample)
    env_air, env_sample = smooth(np.abs(z_air)), smooth(np.abs(z_sample))
    ratio = z_sample * np.conj(z_air)
    return f, env_sample / env_air, smooth(ratio / np.abs(ratio), 501), env_sample


def noise_floor(f, env):
    """Envelope above 0.96 THz if the sample is opaque there, otherwise 0."""
    if f[-1] < 0.97:
        return 0.0
    top = np.median(env[f > 0.96])
    return top if top < 0.02 * env.max() else 0.0


def fit(f, T, psi, d, tand, tau, eps=None, amp_only=False):
    """Least-squares fit of ln|t| (weight 5%) and of the phase (weight 0.1 rad).

    The phase may be off by a constant, because a small frequency error between the two scans moves
    all fringes by the same phase. Returns [eps_L, sigma0], their errors, |t| and phase of the model.
    """
    def model(x):
        eps_l, sigma0 = x if eps is None else (eps, x[0])
        t = slab_t(f, np.sqrt(eps_complex(f, eps_l, sigma0, tand, tau)), d)
        phase = np.unwrap(np.angle(t))
        return np.abs(t), phase + np.mean(psi - phase)

    def residual(x):
        T_model, phase = model(x)
        amplitude = np.log(T / T_model) / 0.05
        return amplitude if amp_only else np.concatenate([amplitude, (psi - phase) / 0.1])

    best = None
    for sigma_start in (1, 10, 100, 1000):
        for eps_start in ((9.5, 10.5, 11.5, 12.5) if eps is None else (eps,)):
            if eps is None:
                r = least_squares(residual, [eps_start, sigma_start], bounds=([6, 0], [16, 1e5]))
            else:
                r = least_squares(residual, [sigma_start], bounds=(0, 1e5))
            if best is None or r.cost < best.cost:
                best = r

    J = best.jac
    cov = np.linalg.pinv(J.T @ J) * 2 * best.cost / (len(best.fun) - len(best.x))
    err = np.sqrt(np.diag(cov))
    x = best.x
    if eps is not None:
        x, err = np.array([eps, x[0]]), np.array([0, err[0]])
    return x, err, *model(best.x)


def fit_scans(air_path, sample_path, thickness_um, band='0.22-0.95', exclude='440-456,545-570,742-762',
              mu=100.0, tand=0.009, snr=5.0, eps=None, amp_only=False):
    """Fit one scan pair. Returns everything the figure and the printed summary need."""
    f, T, shift, env = measured(air_path, sample_path)
    floor = noise_floor(f, env)
    low, high = (float(v) for v in band.split('-'))
    keep = (f > low) & (f < high) & outside(f, exclude) & (env > snr * max(floor, 1e-12))
    psi = np.unwrap(np.angle(shift[keep]))

    tau = mu * 1e-4 * MSTAR / Q
    p, err, model_T, model_ph = fit(f[keep], T[keep], psi, thickness_um, tand, tau, eps, amp_only)
    fg = np.linspace(0.2, 1.0, 401)
    n, kappa, alpha = optical_constants(fg, eps_complex(fg, *p, tand, tau))
    return dict(f=f, T=T, keep=keep, fk=f[keep], psi=psi, model_T=model_T, model_ph=model_ph, p=p, err=err,
                n_cm3=p[1] / (Q * mu * 1e-4) / 1e6, mu=mu, tand=tand, tau=tau, d_um=thickness_um,
                fg=fg, nr=n, kappa=kappa, alpha=alpha, floor=floor)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('air')
    ap.add_argument('sample')
    ap.add_argument('thickness_um', type=float)
    ap.add_argument('out')
    ap.add_argument('--band', default='0.22-0.95', help='THz')
    ap.add_argument('--exclude', default='440-456,545-570,742-762', help='GHz, water lines')
    ap.add_argument('--mu', type=float, default=100.0, help='cm^2/Vs, only used for n and tau')
    ap.add_argument('--tand', type=float, default=0.009, help='loss tangent of the lattice, fixed')
    ap.add_argument('--snr', type=float, default=5.0, help='smallest envelope to use, in noise floors')
    ap.add_argument('--eps', type=float, help='fix eps_L, for example when the phase drifted')
    ap.add_argument('--amp-only', action='store_true', help='fit the envelope only')
    a = ap.parse_args()

    r = fit_scans(a.air, a.sample, a.thickness_um, a.band, a.exclude, a.mu, a.tand, a.snr, a.eps, a.amp_only)
    rms_T = np.sqrt(np.mean((r['T'][r['keep']] - r['model_T'])**2))
    rms_phase = np.sqrt(np.mean((r['psi'] - r['model_ph'])**2))
    print(f"eps_L {r['p'][0]:.2f} +- {r['err'][0]:.2f}   sigma0 {r['p'][1]:.3g} +- {r['err'][1]:.2g} S/m   "
          f"n {r['n_cm3']:.2e} cm^-3 (mu {a.mu:g})   band {r['fk'][0]:.3f}-{r['fk'][-1]:.3f} THz   "
          f"rms T {rms_T:.4f}  rms phase {rms_phase:.2f} rad   floor {r['floor']:.3f} nA")
    for x in (0.3, 0.5, 0.7, 0.9):
        i = np.argmin(np.abs(r['fg'] - x))
        print(f"   {x:.1f} THz: n {r['nr'][i]:.3f}  kappa {r['kappa'][i]:.4f}  alpha {r['alpha'][i]:.1f} 1/cm")
    np.savez(a.out + '_fit.npz', **r)


if __name__ == '__main__':
    main()
