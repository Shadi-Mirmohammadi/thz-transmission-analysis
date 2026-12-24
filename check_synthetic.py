"""Write the synthetic scans, fit them with slabfit.py and slab_drude_fit.py, and compare the results
with the values the scans were made from.

usage: python check_synthetic.py
Writes synthetic/*.txt and figures/synthetic_recovery.png.
"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import make_synthetic_scans as synthetic
import slab_drude_fit
import slabfit
from thz_common import C, PLOT_STYLE, load

GREY, BLUE, ORANGE = '#8C8C8C', '#0072B2', '#D55E00'
THICKNESS_GUESS = 550       # um, 10 % too thick on purpose


def fit_low_loss_slab(folder):
    """slabfit.py: index, extinction and thickness are all unknown."""
    f, T = slabfit.transmission(f'{folder}/air.txt', f'{folder}/slab.txt')
    n_guess = C / (2 * slabfit.fringe_spacing(f, T) * THICKNESS_GUESS)
    p = slabfit.fit(f, T, n_guess, THICKNESS_GUESS).x
    n, kappa = slabfit.index(p, 0.6)
    return dict(f=f, T=T, model_T=slabfit.model(p, f), n=n, kappa=kappa, d=p[5] * 1000)


def fit_conductive_slabs(folder):
    """slab_drude_fit.py: lattice permittivity and conductivity are unknown, the thickness is given."""
    return {sigma: slab_drude_fit.fit_scans(f'{folder}/air.txt', f'{folder}/conductive_{sigma}.txt',
                                            synthetic.THICKNESS, exclude='', tand=synthetic.TAND)
            for sigma in synthetic.SIGMAS}


def print_table(slab, conductive):
    n, kappa, d = synthetic.INDEX.real, synthetic.INDEX.imag, synthetic.THICKNESS
    print('low-loss slab         known   fitted')
    print(f'  n at 0.6 THz     {n:8.3f} {slab["n"]:8.3f}')
    print(f'  kappa at 0.6 THz {kappa:8.4f} {slab["kappa"]:8.4f}')
    print(f'  thickness (um)   {d:8.1f} {slab["d"]:8.1f}')
    print(f'conductive slabs, known eps_L = {synthetic.EPS_L:g}')
    print('  known sigma (S/m)   fitted sigma      fitted eps_L')
    for sigma, r in conductive.items():
        (eps_l, sigma_fit), (eps_err, sigma_err) = r['p'], r['err']
        print(f'  {sigma:17d}   {sigma_fit:5.2f} +- {sigma_err:.2f}    {eps_l:.3f} +- {eps_err:.3f}')


def plot(folder, slab, conductive, path):
    plt.rcParams.update(PLOT_STYLE)
    plt.rcParams['font.size'] = 10
    fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(8, 6.4))
    fig.suptitle('Synthetic scans: known values and what the fits return', fontsize=12)

    for name, color in (('air', GREY), ('slab', BLUE)):
        f, current = load(f'{folder}/{name}.txt')
        near = (f >= 0.5) & (f <= 0.5015)
        a.plot(f[near] * 1000, current[near], '.-', color=color, lw=1.2, ms=4, label=name)
    a.set_xticks([500, 500.5, 501, 501.5])
    a.set_ylim(-9, 12)
    a.set_xlabel('Frequency (GHz)')
    a.set_ylabel('Photocurrent (nA)')
    a.set_title('(a) Two of the scans, 1.5 GHz shown', loc='left', fontsize=10)
    a.legend(loc='upper right', ncol=2)

    b.plot(slab['f'], slab['T'], color=BLUE, lw=1, label='from the scans')
    b.plot(slab['f'], slab['model_T'], color=ORANGE, lw=1.5, label='fit')
    b.set_ylim(0.3, 1.15)
    b.set_title('(b) Low-loss slab', loc='left', fontsize=10)
    b.text(0.03, 0.03, f'known: n = {synthetic.INDEX.real:g}, κ = {synthetic.INDEX.imag:.3f}, '
           f'd = {synthetic.THICKNESS:.0f} µm\n'
           f'fitted: n = {slab["n"]:.3f}, κ = {slab["kappa"]:.4f}, d = {slab["d"]:.0f} µm',
           transform=b.transAxes, fontsize=9)

    r = conductive[20]
    c.plot(r['f'], r['T'], color=BLUE, lw=1, label='from the scans')
    c.plot(r['fk'], r['model_T'], color=ORANGE, lw=1.5, label='fit')
    c.set_ylim(0, 0.62)
    c.set_title('(c) Conductive slab', loc='left', fontsize=10)
    c.text(0.03, 0.03, f'known: ε = {synthetic.EPS_L:g}, σ = 20 S/m\n'
           f'fitted: ε = {r["p"][0]:.2f}, σ = {r["p"][1]:.1f} S/m', transform=c.transAxes, fontsize=9)
    for ax in (b, c):
        ax.set_xlabel('Frequency (THz)')
        ax.set_ylabel('Transmission |t| (field)')
        ax.legend(loc='upper right', ncol=2)

    d.loglog([3, 200], [3, 200], '-', color=GREY, lw=1, label='fitted = known')
    fitted = [r['p'][1] for r in conductive.values()]
    d.loglog(synthetic.SIGMAS, fitted, 'o', ms=7, color=ORANGE, label='fits')
    d.set_xticks(synthetic.SIGMAS, synthetic.SIGMAS)
    d.set_yticks(synthetic.SIGMAS, synthetic.SIGMAS)
    d.minorticks_off()
    d.set_xlabel('Known conductivity (S/m)')
    d.set_ylabel('Fitted conductivity (S/m)')
    d.set_title('(d) All conductive slabs', loc='left', fontsize=10)
    d.legend(loc='upper left')

    fig.tight_layout()
    fig.savefig(path, dpi=200)


def main():
    synthetic.write_scans('synthetic')
    slab, conductive = fit_low_loss_slab('synthetic'), fit_conductive_slabs('synthetic')
    print_table(slab, conductive)
    os.makedirs('figures', exist_ok=True)
    plot('synthetic', slab, conductive, 'figures/synthetic_recovery.png')
    print('saved figures/synthetic_recovery.png')


if __name__ == '__main__':
    main()
