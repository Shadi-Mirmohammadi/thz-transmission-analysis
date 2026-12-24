"""The fits return the values that make_synthetic_scans.py put into the scans, and the commands run."""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import check_synthetic
import make_synthetic_scans as synthetic
import slab_drude_fit
import slabfit
from thz_common import C

REPO = Path(__file__).parent.parent
F = synthetic.FREQUENCY


@pytest.fixture(scope='module')
def scans(tmp_path_factory):
    folder = tmp_path_factory.mktemp('scans')
    synthetic.write_scans(folder)
    return folder


def fit_conductive(folder, sigma, thickness=synthetic.THICKNESS, **options):
    return slab_drude_fit.fit_scans(folder / 'air.txt', folder / f'conductive_{sigma}.txt', thickness,
                                    tand=synthetic.TAND, exclude='', **options)


def run(folder, *command):
    done = subprocess.run([sys.executable, REPO / command[0], *command[1:]], cwd=folder,
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    return done.stdout


def test_low_loss_slab_from_a_wrong_thickness_guess(scans):
    slab = check_synthetic.fit_low_loss_slab(scans)             # starts from 550 um
    assert slab['n'] == pytest.approx(3.0, rel=0.01)
    assert slab['d'] == pytest.approx(500.0, rel=0.01)
    assert slab['n'] * slab['d'] == pytest.approx(1500.0, rel=0.002)
    assert slab['kappa'] == pytest.approx(0.010, abs=0.001)


def test_absorbing_slab_has_no_fringes_to_count(scans):
    f, T = slabfit.transmission(scans / 'air.txt', scans / 'conductive_100.txt')
    with pytest.raises(ValueError, match='slab_drude_fit.py'):
        slabfit.fringe_spacing(f, T)


@pytest.mark.parametrize('sigma', synthetic.SIGMAS)
def test_conductive_slab(scans, sigma):
    r = fit_conductive(scans, sigma)
    assert r['p'][0] == pytest.approx(9.0, abs=0.03)
    assert r['p'][1] == pytest.approx(sigma, rel=0.02)
    assert r['n_cm3'] == pytest.approx(1e16 * sigma / 16.02, rel=0.02)      # 16.02 S/m = q*1e16 cm^-3*mu


def test_errors_agree_with_the_scatter_between_repeated_scans(tmp_path):
    fits = []
    for seed in range(8):
        synthetic.write_scans(tmp_path, seed=seed)
        r = fit_conductive(tmp_path, 20)
        fits.append((r['p'], r['err']))
    values, errors = np.array(fits).transpose(1, 0, 2)
    ratio = errors.mean(axis=0) / values.std(axis=0, ddof=1)
    assert np.all((ratio > 0.5) & (ratio < 2))


def test_a_thickness_error_goes_into_the_permittivity(scans):
    """1% too thick. The fringe spacing fixes n*d, the phase fixes (n - 1)*d, and the fit lies between."""
    r = fit_conductive(scans, 20, thickness=505.0)
    assert (3 / 1.01)**2 < r['p'][0] < (1 + 2 / 1.01)**2


def test_a_level_change_goes_into_index_and_thickness(tmp_path):
    """Sample scan 2% too low, as from a drift of the THz power: n and d move apart, n*d stays."""
    rng = np.random.default_rng(0)
    t = synthetic.relative_to_air(F, [(synthetic.INDEX, 500.0)])
    synthetic.write_scan(tmp_path / 'air.txt', F, synthetic.photocurrent(F, np.ones_like(F), rng))
    synthetic.write_scan(tmp_path / 'slab.txt', F, 0.98 * synthetic.photocurrent(F, t, rng))
    slab = check_synthetic.fit_low_loss_slab(tmp_path)
    assert slab['n'] > 3.03 and slab['d'] < 495
    assert slab['n'] * slab['d'] == pytest.approx(1500.0, rel=0.002)


def test_a_path_drift_between_the_scans(tmp_path):
    """50 um of drift is read as permittivity. With eps_L fixed and the envelope only, sigma is right."""
    rng = np.random.default_rng(0)
    t = synthetic.relative_to_air(F, [(synthetic.conductive_index(F, 9.0, 0.010, 20), 500.0)])
    drift = np.exp(2j * np.pi * F * 50 / C)
    synthetic.write_scan(tmp_path / 'air.txt', F, synthetic.photocurrent(F, np.ones_like(F), rng))
    synthetic.write_scan(tmp_path / 'conductive_20.txt', F, synthetic.photocurrent(F, t * drift, rng))
    assert fit_conductive(tmp_path, 20)['p'][0] > 9.3
    assert fit_conductive(tmp_path, 20, eps=9.0, amp_only=True)['p'][1] == pytest.approx(20, rel=0.02)


def test_a_frequency_offset_between_the_scans(tmp_path):
    """A sample scan that is off by 0.02 GHz turns the phase by the same angle everywhere, and the
    constant offset in the phase fit takes it up."""
    rng = np.random.default_rng(0)
    shifted = F + 0.00002
    t = synthetic.relative_to_air(shifted, [(synthetic.conductive_index(shifted, 9.0, 0.010, 20), 500.0)])
    synthetic.write_scan(tmp_path / 'air.txt', F, synthetic.photocurrent(F, np.ones_like(F), rng))
    synthetic.write_scan(tmp_path / 'conductive_20.txt', F, synthetic.photocurrent(shifted, t, rng))
    r = fit_conductive(tmp_path, 20)
    assert r['p'][0] == pytest.approx(9.0, abs=0.03)
    assert r['p'][1] == pytest.approx(20, rel=0.02)


def test_a_slab_that_is_too_absorbing(tmp_path):
    """At 300 S/m the signal is below the noise. sigma0 comes out much too low, and the script says so."""
    rng = np.random.default_rng(0)
    t = synthetic.relative_to_air(F, [(synthetic.conductive_index(F, 9.0, 0.010, 300), 500.0)])
    synthetic.write_scan(tmp_path / 'air.txt', F, synthetic.photocurrent(F, np.ones_like(F), rng))
    synthetic.write_scan(tmp_path / 'dark.txt', F, synthetic.photocurrent(F, t, rng))
    printed = run(tmp_path, 'slab_drude_fit.py', 'air.txt', 'dark.txt', '500', 'dark', '--tand', '0.010')
    assert 'close to the noise' in printed
    assert np.load(tmp_path / 'dark_fit.npz')['p'][1] < 250


def test_slabfit_command(scans):
    printed = run(scans, 'slabfit.py', 'air.txt', 'slab.txt', '550', 'fit.png')
    assert 'fringe spacing 100' in printed
    line = next(line for line in printed.splitlines() if line.startswith('  0.5 THz'))
    alpha = float(line.split('alpha=')[1].split()[0])
    assert alpha == pytest.approx(4 * np.pi * 0.010 / 0.05996, rel=0.1)     # wavelength 0.05996 cm
    assert (scans / 'fit.png').exists() and not (scans / 'fit.png.png').exists()
    f, eps, tand = np.loadtxt(scans / 'fit_dataset.csv', delimiter=',', skiprows=1).T
    assert eps == pytest.approx(9.0, abs=0.2)
    assert tand == pytest.approx(2 * 0.010 / 3, abs=0.001)


def test_eps_models_command_and_figure(scans):
    printed = run(scans, 'eps_models.py', 'air.txt', 'slab.txt', '500', 'bare')
    constant = next(line for line in printed.splitlines() if line.startswith('const'))
    assert float(constant.split('[')[1].split(']')[0]) == pytest.approx(9.0, abs=0.03)
    (scans / 'points.csv').write_text('f_THz,eps1_c,eps1_a\n0.5,9.0,9.0\n1.0,9.1,9.1\n')
    run(scans, 'plot_eps_models.py', 'bare_fits.npz', 'points.csv', 'eps_figure')
    assert (scans / 'eps_figure.png').exists()


def test_slab_drude_fit_command_and_figure(scans):
    printed = run(scans, 'slab_drude_fit.py', 'air.txt', 'conductive_20.txt', '500', 'twenty',
                  '--band', '0.35-0.95')
    assert 'close to the noise' not in printed
    run(scans, 'slab_drude_fit.py', 'air.txt', 'slab.txt', '500', 'low', '--eps', '9', '--amp-only')
    run(scans, 'plot_slab_fits.py', 'figure', '20 S/m, first=twenty_fit.npz', 'low loss=low_fit.npz',
        '--limit', 'other=twenty_fit.npz=200')
    header, *rows = (scans / 'figure_kappa_alpha.csv').read_text().splitlines()
    assert len(header.split(',')) == len(rows[0].split(',')) == 7
    assert (scans / 'figure.png').exists()


def test_a_coarse_step_gives_no_noise_warning(tmp_path):
    """0.1 GHz steps, no noise: the window of the phase average must not grow with the step."""
    f = np.arange(0.2, 1.0, 0.0001)
    t = synthetic.relative_to_air(f, [(synthetic.conductive_index(f, 10.7, 0.009, 20), 650.0)])
    for name, sample in (('air', np.ones_like(f)), ('sample', t)):
        current = 20 * np.abs(sample) * np.cos(4 * np.pi * f * 1000 + np.angle(sample))     # 0.5 GHz fringes
        synthetic.write_scan(tmp_path / f'{name}.txt', f, current)
    r = slab_drude_fit.fit_scans(tmp_path / 'air.txt', tmp_path / 'sample.txt', 650.0, exclude='')
    assert r['steady'].min() > 0.95


def test_amp_only_does_not_use_the_phase():
    f = np.linspace(0.25, 0.95, 700)
    t = synthetic.relative_to_air(f, [(synthetic.conductive_index(f, 9.0, 0.010, 20), 500.0)])
    tau = 100e-4 * slab_drude_fit.MSTAR / slab_drude_fit.Q
    p, *_ = slab_drude_fit.fit(f, np.abs(t), 100 * f, 500.0, 0.010, tau, eps=9.0, amp_only=True)
    assert p[1] == pytest.approx(20, rel=1e-3)


def test_values_in_the_table(scans):
    run(scans, 'slab_drude_fit.py', 'air.txt', 'conductive_20.txt', '500', 'table', '--tand', '0.010')
    run(scans, 'plot_slab_fits.py', 'table', 'x=table_fit.npz')
    f, n, kappa, alpha = np.loadtxt(scans / 'table_kappa_alpha.csv', delimiter=',', skiprows=1).T
    N = synthetic.conductive_index(f / 1000, 9.0, 0.010, 20)
    assert (f[0], f[-1]) == (200, 1000)
    assert n == pytest.approx(N.real, rel=0.01) and kappa == pytest.approx(N.imag, rel=0.01)
    assert alpha == pytest.approx(4 * np.pi * f * 1e9 * N.imag / 299792458 / 100, rel=0.01)


def test_band_and_exclude(scans):
    r = slab_drude_fit.fit_scans(scans / 'air.txt', scans / 'conductive_20.txt', 500.0, band='0.35-0.80',
                                 exclude='440-456')
    assert r['fk'][0] == pytest.approx(0.35, abs=0.001) and r['fk'][-1] == pytest.approx(0.80, abs=0.001)
    assert not np.any((r['fk'] >= 0.440) & (r['fk'] <= 0.456))
