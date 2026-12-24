"""Figure for eps_models.py: (a) eps' along c from the literature, the phonon model and the fits;
(b) measured bare transmission with the fitted linear and phonon-shape models.

usage: python plot_eps_models.py out_prefix_fits.npz points.csv figure_prefix
points.csv: f_THz,eps1_c,eps1_a read from Fig. 2b of Jiang et al., Photonics 9, 233 (2022).
Other literature values: Fiedler et al., ECS J. Solid State Sci. Technol. 8, Q3083 (2019);
Gopalan et al., Appl. Phys. Lett. 117, 252103 (2020).
"""
import argparse

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from eps_models import eps_model, lorentz_eps, transmission
from thz_common import PLOT_STYLE

VERM, BLUE, INK, GREY = '#D55E00', '#0072B2', '#222222', '#8C8C8C'


def plot_permittivity(ax, z, points):
    f, line, phonon = z['f'], z['linear'], z['lorentz']
    fg = np.linspace(0, 3, 400)
    ax.axvspan(f[0], f[-1], color='#EEEEEE', lw=0)
    ax.plot(points[:, 0], points[:, 1], 'o', ms=4.5, mfc='white', mec=INK, mew=1,
            label='Jiang 2022, THz-TDS (dark)')
    ax.plot(fg, lorentz_eps(fg, 'c').real, '-', color=BLUE, lw=2, label='phonon model, Schubert 2016')
    ax.plot(fg, eps_model('lorentz', phonon, fg), '--', color=BLUE, lw=2,
            label=f'this work, phonon shape with fitted level ({phonon[0]:.2f} at 0 THz)')
    sign = '+' if line[1] >= 0 else '-'
    ax.plot(f, eps_model('linear', line, f), '-', color=VERM, lw=3,
            label=f'this work, straight line: {line[0]:.2f} {sign} {abs(line[1]):.2f} f')
    ax.errorbar([0.03], [12.4], yerr=[0.4], fmt='s', ms=5, color=INK, capsize=3, lw=1,
                label='Fiedler 2019, static, normal to (001)')
    ax.plot([0.2, 1.0], [12.4, 12.4], ':', color=INK, lw=1.5, label='Gopalan 2020, THz (no dispersion)')

    low, high = ax.get_ylim()
    ax.set_ylim(low, high + 0.45 * (high - low))        # room for the legend
    ax.text(f.mean(), 0.985, 'measured\nband', transform=ax.get_xaxis_transform(), ha='center', va='top',
            fontsize=8, color='#555555')
    ax.set_xlim(0, 3)
    ax.set_xlabel('Frequency (THz)')
    ax.set_ylabel("ε' along c")
    ax.set_title('(a) Permittivity along c', loc='left', fontsize=11)
    ax.legend(loc='upper left', fontsize=8.5, bbox_to_anchor=(0.0, 0.92))


def plot_transmission(ax, z):
    f, rms = z['f'], dict(zip(('const', 'linear', 'quadratic', 'lorentz'), z['rms']))
    ax.plot(f * 1000, z['T'], '-', color=GREY, lw=1.2, label=f'measured, bare {z["d_um"]:.0f} µm')
    ax.plot(f * 1000, transmission('linear', z['linear'], f, z['d_um']), '-', color=VERM, lw=1.6,
            label=f'straight-line ε, rms {rms["linear"]:.3f}')
    ax.plot(f * 1000, transmission('lorentz', z['lorentz'], f, z['d_um']), '--', color=BLUE, lw=1.6,
            label=f'phonon-shape ε, rms {rms["lorentz"]:.3f}')
    ax.fill_between(f * 1000, 0, 1, where=~z['keep'], transform=ax.get_xaxis_transform(),
                    color='#E3E3E3', lw=0, zorder=0, label='not fitted')
    ax.set_xlim(f[0] * 1000, f[-1] * 1000)
    ax.set_ylim(0.15, 1.08)
    ax.set_xlabel('Frequency (GHz)')
    ax.set_ylabel('Transmission |t| (field)')
    flat = z['T'][z['keep']].std()
    ax.set_title(f'(b) Bare slab (a flat line has rms {flat:.2f})', loc='left', fontsize=11)
    ax.legend(loc='lower left', fontsize=8.5, ncol=2, frameon=True, framealpha=1, edgecolor='none')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('fits')
    ap.add_argument('points')
    ap.add_argument('out')
    a = ap.parse_args()

    plt.rcParams.update(PLOT_STYLE)
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.3), gridspec_kw={'width_ratios': [1.15, 1]})
    z = np.load(a.fits)
    plot_permittivity(left, z, np.genfromtxt(a.points, delimiter=',', skip_header=1))
    plot_transmission(right, z)
    fig.tight_layout()
    fig.savefig(a.out + '.png', dpi=200)
    fig.savefig(a.out + '.pdf')
    print('saved', a.out + '.png')


if __name__ == '__main__':
    main()
