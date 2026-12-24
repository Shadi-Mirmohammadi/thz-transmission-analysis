"""Conductive slab: lattice permittivity and DC conductivity from a CW-THz (photomixing) scan pair,
using both the envelope (amplitude) and the phase of the photocurrent fringes.

Model: eps(f) = eps_L*(1 + i*tand_L) + i*sigma(f)/(w*eps0), sigma(f) = sigma0/(1 - i*w*tau)
  tau follows from the assumed mobility (tau = mu*m*/q); below 1 THz it hardly matters.
Outputs sigma0, eps_L, carrier density n = sigma0/(q*mu), kappa(f) and the power absorption
coefficient alpha(f) = 4*pi*f*kappa/c.

The phase fit needs a sample in the longer arm, where it brings the photocurrent fringes closer
together. If the path drifted between the two scans the phase is wrong; then fix eps_L and fit the
envelope only (--eps 10.7 --amp-only). The +- values do not include errors of thickness and tand_L.

usage: python slab_drude_fit.py air.txt sample.txt thickness_um out_prefix
       [--band 0.22-0.95] [--exclude 440-456,545-570,742-762] [--mu 100] [--tand 0.009] [--snr 5]
       [--eps 10.7] [--amp-only]
Writes out_prefix_fit.npz, which plot_slab_fits.py reads.
"""
import argparse

import numpy as np
from scipy.optimize import least_squares

from thz_common import absorption, analytic, load_pair, outside, slab_t, smooth

EPS0 = 8.8541878e-12           # F/m
Q = 1.602177e-19               # C
MSTAR = 0.28 * 9.10938e-31     # electron effective mass of beta-Ga2O3, kg
EPS_LIMITS = (6, 16)           # range searched for eps_L


def eps_complex(f, eps_l, sigma0, tand, tau):
    """Permittivity at f (THz): lattice with a fixed loss tangent plus Drude electrons (sigma0 in S/m)."""
    w = 2 * np.pi * f * 1e12
    sigma = sigma0 / (1 - 1j * w * tau)
    return eps_l * (1 + 1j * tand) + 1j * sigma / (w * EPS0)


def optical_constants(f, eps):
    """n, kappa and the power absorption coefficient alpha (1/cm)."""
    N = np.sqrt(eps)
    return N.real, N.imag, absorption(f, N.imag)


def measured(air_path, sample_path):
    """Frequency, |t|, fringe phase shift and sample envelope. The phase shift is the average of complex
    numbers of length 1: its angle is the phase, its length is 1 for a steady phase and near 0 for noise."""
    f, air, sample = load_pair(air_path, sample_path)
    z_air, z_sample = analytic(air), analytic(sample)
    env_air, env_sample = smooth(np.abs(z_air)), smooth(np.abs(z_sample))
    ratio = z_sample * np.conj(z_air)
    points = 2 * round(0.01 / np.median(np.diff(f))) + 1        # 20 GHz, for any step size
    if f.size <= points:
        raise ValueError('the scans must have more than 20 GHz in common')
    window = smooth(np.ones(f.size), points)    # below 1 at the ends, where the window leaves the scan
    return f, env_sample / env_air, smooth(ratio / np.abs(ratio), points) / window, env_sample


def noise_floor(f, env):
    """Envelope above 0.96 THz if the sample is opaque there, otherwise 0."""
    if f[-1] < 0.97:
        return 0.0
    top = np.median(env[f > 0.96])
    return top if top < 0.02 * env.max() else 0.0


def fit(f, T, psi, d, tand, tau, eps=None, amp_only=False):
    """Least-squares fit of ln|t| (weight 5%) and of the phase psi (weight 0.1 rad).

    A constant phase offset is allowed, because a small frequency error between the two scans moves
    all fringes by the same phase. Returns [eps_L, sigma0], their errors, and |t| and phase of the fit.
    """
    def model(x):                               # x = [sigma0, eps_L], or [sigma0] if eps_L is fixed
        eps_l = x[1] if eps is None else eps
        t = slab_t(f, np.sqrt(eps_complex(f, eps_l, x[0], tand, tau)), d)
        return np.abs(t), np.unwrap(np.angle(t))

    def residual(x, use=slice(None)):
        T_model, phase = model(x)
        amplitude = np.log(T / T_model)[use] / 0.05
        if amp_only:
            return amplitude
        difference = (psi - phase)[use]
        return np.concatenate([amplitude, (difference - difference.mean()) / 0.1])

    starts = [[s] for s in (1, 10, 100, 1000)]
    bounds = ([0], [1e5])
    if eps is None:
        starts = [[s, e] for (s,) in starts for e in (9.5, 10.5, 11.5, 12.5)]
        bounds = ([0, EPS_LIMITS[0]], [1e5, EPS_LIMITS[1]])
    best = min((least_squares(residual, x, bounds=bounds) for x in starts), key=lambda r: r.cost)

    # Errors: repeat the fit ten times, each time without one tenth of the band (jackknife). The points
    # are smoothed and therefore not independent, so counting them would give far too small errors.
    part = np.arange(f.size) * 10 // f.size
    trials = np.array([least_squares(residual, best.x, bounds=bounds, args=(part != i,)).x
                       for i in range(10)])
    err = np.sqrt(0.9 * np.sum((trials - trials.mean(axis=0))**2, axis=0))

    T_model, phase = model(best.x)
    if eps is None:
        p, err = best.x[::-1], err[::-1]
    else:
        p, err = np.array([eps, best.x[0]]), np.array([0, err[0]])
    return p, err, T_model, phase + np.mean(psi - phase)


def fit_scans(air_path, sample_path, thickness_um, band='0.22-0.95', exclude='440-456,545-570,742-762',
              mu=100.0, tand=0.009, snr=5.0, eps=None, amp_only=False):
    """Fit one scan pair. Returns everything the figure and the printed summary need."""
    f, T, shift, env = measured(air_path, sample_path)
    floor = noise_floor(f, env)
    low, high = (float(v) for v in band.split('-'))
    inside = (f > f[0] + 0.01) & (f < f[-1] - 0.01)     # the moving averages run off the scan there
    keep = inside & (f > low) & (f < high) & outside(f, exclude) & (env > snr * max(floor, 1e-12))
    use = np.flatnonzero(keep)[::10]            # neighboring points share the same moving average
    if use.size < 20:
        raise ValueError(f'too few points: scan {f[0]:.3f} to {f[-1]:.3f} THz, --band {band} (THz)')
    psi = np.unwrap(np.angle(shift[use]))

    tau = mu * 1e-4 * MSTAR / Q
    p, err, model_T, model_ph = fit(f[use], T[use], psi, thickness_um, tand, tau, eps, amp_only)
    fg = np.linspace(0.2, 1.0, 401)
    n, kappa, alpha = optical_constants(fg, eps_complex(fg, *p, tand, tau))
    return dict(f=f, T=T, keep=keep, fk=f[use], Tk=T[use], psi=psi, model_T=model_T, model_ph=model_ph,
                p=p, err=err, n_cm3=p[1] / (Q * mu * 1e-4) / 1e6, mu=mu, tand=tand, tau=tau,
                d_um=thickness_um, fg=fg, nr=n, kappa=kappa, alpha=alpha, floor=floor,
                steady=np.abs(shift[use]))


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

    r = fit_scans(a.air, a.sample, a.thickness_um, a.band, a.exclude,
                  a.mu, a.tand, a.snr, a.eps, a.amp_only)
    rms_T = np.sqrt(np.mean((r['Tk'] - r['model_T'])**2))
    rms_phase = np.sqrt(np.mean((r['psi'] - r['model_ph'])**2))
    eps_error = f"+- {r['err'][0]:.2f}" if a.eps is None else '(fixed)'
    print(f"eps_L {r['p'][0]:.2f} {eps_error}   sigma0 {r['p'][1]:.3g} +- {r['err'][1]:.2g} S/m   "
          f"n {r['n_cm3']:.2e} cm^-3 (mu {a.mu:g})   band {r['fk'][0]:.3f}-{r['fk'][-1]:.3f} THz   "
          f"rms T {rms_T:.4f} (flat line {r['Tk'].std():.4f})  rms phase {rms_phase:.2f} rad   "
          f"floor {r['floor']:.3f} nA")
    if a.eps is None and min(abs(r['p'][0] - limit) for limit in EPS_LIMITS) < 0.01:
        print('   eps_L stopped at its limit: the phase does not fit, use --eps with --amp-only')
    weak = np.mean(r['steady'] < 0.9)
    if weak > 0.05:
        print(f'   the fringe phase is unsteady in {100 * weak:.0f}% of the band: the signal is close to the '
              'noise,\n   |t| too high and sigma0 too low. Narrow --band or read sigma0 as a lower limit')
    for x in (0.3, 0.5, 0.7, 0.9):
        i = np.argmin(np.abs(r['fg'] - x))
        n, kappa, alpha = r['nr'][i], r['kappa'][i], r['alpha'][i]
        print(f'   {x:.1f} THz: n {n:.3f}  kappa {kappa:.4f}  alpha {alpha:.1f} 1/cm')
    np.savez(a.out + '_fit.npz', **r)


if __name__ == '__main__':
    main()
