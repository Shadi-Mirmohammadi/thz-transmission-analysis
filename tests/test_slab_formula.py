"""The slab formula and the Drude permittivity against textbook limits and a transfer matrix."""
import numpy as np
import pytest

from eps_models import lorentz_eps
from make_synthetic_scans import relative_to_air, transfer_matrix
from slab_drude_fit import eps_complex, optical_constants
from thz_common import slab_t

C = 299.792458                          # um*THz
F = np.linspace(0.2, 1.0, 801)          # THz


def test_lossless_slab_at_the_fringe_maxima_and_minima():
    """|t| = 1 where the slab is a whole number of half wavelengths thick, 2n/(n^2 + 1) halfway between."""
    n, d = 3.4, 500.0
    order = np.arange(3, 11)
    assert np.abs(slab_t(order * C / (2 * n * d), n, d)) == pytest.approx(1)
    assert np.abs(slab_t((order + 0.5) * C / (2 * n * d), n, d)) == pytest.approx(2 * n / (n**2 + 1))


@pytest.mark.parametrize('N', [1.5, 3 + 0.01j, 3.5 + 0.4j])
def test_slab_formula_gives_the_same_as_the_transfer_matrix(N):
    assert slab_t(F, N, 400.0) == pytest.approx(relative_to_air(F, [(N, 400.0)]))


def test_transfer_matrix_conserves_energy():
    r, t = transfer_matrix(F, [(3.0, 500.0), (1.5, 200.0)])
    assert np.abs(r)**2 + np.abs(t)**2 == pytest.approx(1)
    r, t = transfer_matrix(F, [(3.0 + 0.01j, 500.0)])
    assert np.all(np.abs(r)**2 + np.abs(t)**2 < 1)


def test_no_slab():
    assert slab_t(F, 3.4 + 0.1j, 0.0) == pytest.approx(1)
    assert slab_t(F, 1.0, 500.0) == pytest.approx(1)


def test_thin_conducting_film():
    """A film much thinner than its skin depth transmits 1/(1 + Z0*sigma*d/2)."""
    sigma, d = 1e5, 0.05                # S/m, um
    t = slab_t(F, np.sqrt(eps_complex(F, 4.0, sigma, tand=0, tau=0)), d)
    assert t == pytest.approx(1 / (1 + 376.73 * sigma * d * 1e-6 / 2), rel=2e-3)


def test_absorption_of_a_good_conductor():
    """The power absorption coefficient is 2/(skin depth)."""
    sigma = 1e6                         # S/m
    _, _, alpha = optical_constants(F, eps_complex(F, 10.0, sigma, tand=0, tau=0))
    skin_depth = np.sqrt(2 / (4e-7 * np.pi * sigma * 2 * np.pi * F * 1e12))         # m
    assert alpha == pytest.approx(2 / skin_depth / 100, rel=2e-3)                   # 1/cm


def test_free_electrons_lower_the_permittivity():
    """At w*tau = 1 the real part of the conductivity is halved and eps' drops by sigma0*tau/(2*eps0)."""
    f, sigma, eps0 = 0.5, 20.0, 8.854e-12
    w = 2 * np.pi * f * 1e12
    eps = eps_complex(f, 9.0, sigma, tand=0, tau=1 / w)
    assert eps.imag * w * eps0 == pytest.approx(sigma / 2, rel=1e-3)
    assert eps.real == pytest.approx(9.0 - sigma / w / (2 * eps0), rel=1e-3)


def test_phonon_model_against_other_values_in_the_paper():
    """The typed-in TO modes must give the static values and the LO modes that Schubert et al. list."""
    for axis, static in (('c', 11.51), ('a', 11.89), ('b', 11.15)):
        assert lorentz_eps(0.0, axis).real == pytest.approx(static, abs=0.01)
    k = np.arange(100.0, 900.0, 0.1)                                    # 1/cm
    eps = lorentz_eps(k / 33.35641, 'b').real
    upward = k[1:][(eps[:-1] < 0) & (eps[1:] >= 0)]                     # eps' crosses zero at a LO mode
    for mode in (344.7, 558.9, 770.3):
        assert np.abs(upward - mode).min() < 0.01 * mode
