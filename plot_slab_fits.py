"""Figure and table for slab_drude_fit.py results.

(a) measured |t| for every scan, with the fit for the fitted ones
(b) power absorption coefficient: point by point from the envelope (eps_L fixed) and from the fit
(c) extinction coefficient kappa, same way

usage: python plot_slab_fits.py out_prefix "label=fit.npz" ... [--limit "label=fit.npz=sigma"]
  --limit scans are drawn in (a) only; sigma (S/m) is their lower limit, shown in (b) and (c).
  An empty sigma draws only the scan (several scans can share one lower-limit line).
Writes out_prefix.png/.pdf and out_prefix_kappa_alpha.csv (model n, kappa, alpha per fitted scan).
"""
import argparse

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

from slab_drude_fit import eps_complex, optical_constants
from thz_common import PLOT_STYLE, slab_t

COLORS = ['#0072B2', '#56B4E9', '#D55E00', '#E69F00', '#009E73', '#CC79A7']


def permittivity(z, f, sigma):
    return eps_complex(f, z['p'][0], sigma, z['tand'], z['tau'])


def sigma_from_point(z, f, T):
    """Conductivity that gives the measured |t| at one frequency, with eps_L fixed.
    NaN where |t| is higher than the slab would have with no free electrons at all."""
    def excess(sigma):
        return np.abs(slab_t(f, np.sqrt(permittivity(z, f, sigma)), z['d_um'])) - T
    return brentq(excess, 0, 1e5) if excess(0) > 0 else np.nan


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('out')
    ap.add_argument('fits', nargs='+')
    ap.add_argument('--limit', action='append', default=[])
    a = ap.parse_args()

    plt.rcParams.update(PLOT_STYLE)
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(15, 4.4))
    header, columns = ['f_GHz'], []

    for i, item in enumerate(a.fits):
        label, path = item.split('=')
        z, color = np.load(path), COLORS[i % len(COLORS)]
        f, T, fg, (eps_l, sigma0) = z['f'], z['T'], z['fg'], z['p'][:2]
        a1.semilogy(f * 1000, T, '-', color=color, lw=0.6, alpha=0.8, label=f'{label}, measured')
        a1.semilogy(z['fk'] * 1000, z['model_T'], '--', color='#222222', lw=1.2)

        points = np.where(z['keep'])[0][::50]
        sigma = np.array([sigma_from_point(z, f[j], T[j]) for j in points])
        _, kappa, alpha = optical_constants(f[points], permittivity(z, f[points], sigma))
        a2.plot(f[points] * 1000, alpha, 'o', ms=3, mfc='none', mec=color)
        a3.plot(f[points] * 1000, kappa, 'o', ms=3, mfc='none', mec=color)

        n, kappa, alpha = optical_constants(fg, permittivity(z, fg, sigma0))
        a2.plot(fg * 1000, alpha, '-', color=color, lw=2, label=f'{label}: σ = {sigma0:.0f} S/m')
        a3.plot(fg * 1000, kappa, '-', color=color, lw=2, label=f'{label}, ε = {eps_l:.2f}')
        columns += [n, kappa, alpha] if columns else [fg * 1000, n, kappa, alpha]
        name = label.replace(',', '')           # a comma would split the column title in two
        header += [f'{name} n', f'{name} kappa', f'{name} alpha_cm-1']

    for i, item in enumerate(a.limit, start=len(a.fits)):
        label, path, sigma = item.split('=')
        z, color = np.load(path), COLORS[i % len(COLORS)]
        a1.semilogy(z['f'] * 1000, z['T'], '-', color=color, lw=0.6, alpha=0.8, label=f'{label}, measured')
        if sigma:
            fg, short = z['fg'], label.split(',')[0]
            _, kappa, alpha = optical_constants(fg, permittivity(z, fg, float(sigma)))
            a2.plot(fg * 1000, alpha, ':', color=color, lw=2,
                    label=f'{short}: σ ≥ {float(sigma):.0f} S/m (lower limit)')
            a3.plot(fg * 1000, kappa, ':', color=color, lw=2, label=f'{short}, lower limit')

    a1.plot([], [], '--', color='#222222', label='fit')
    a1.set_ylim(1e-3, 1)
    a1.set_ylabel('Transmission |t| (field)')
    a1.set_title('(a) Measured transmission', loc='left', fontsize=11)
    a2.set_ylim(bottom=0)
    a2.set_ylabel('Absorption coefficient α (cm$^{-1}$, power)')
    a2.set_title('(b) Absorption: points = each frequency, line = fit', loc='left', fontsize=11)
    a3.set_ylim(bottom=0)
    a3.set_ylabel('Extinction coefficient κ')
    a3.set_title('(c) κ(ω)', loc='left', fontsize=11)
    for ax, place in ((a1, 'upper right'), (a2, 'center right'), (a3, 'upper right')):
        ax.set_xlim(200, 1000)
        ax.set_xlabel('Frequency (GHz)')
        ax.legend(fontsize=8, loc=place)
    fig.tight_layout()
    fig.savefig(a.out + '.png', dpi=200)
    fig.savefig(a.out + '.pdf')

    np.savetxt(a.out + '_kappa_alpha.csv', np.column_stack(columns), delimiter=',',
               header=','.join(header), comments='', fmt='%.5g')
    print('saved', a.out + '.png')


if __name__ == '__main__':
    main()
