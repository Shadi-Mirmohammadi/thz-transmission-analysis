"""Write synthetic CW-THz scans of invented slabs with known values, in the text format of the spectrometer.

The transmission comes from a transfer matrix instead of the slab formula in thz_common.py, so an error
in either of them shows up when the fits are compared with the known values (check_synthetic.py).

usage: python make_synthetic_scans.py [folder]          (default folder: synthetic)

air.txt              reference scan
slab.txt             low-loss slab: n = 3, kappa = 0.010, 500 um
conductive_*.txt     slabs with eps_L = 9 and 5 to 100 S/m, 500 um, for slab_drude_fit.py
film_*               a thin conducting film on the low-loss slab, for compare_device_hfss.m
photocurrent/*.csv   current against time at 21 pump powers, for photocurrent_vs_power.m
"""
import os
import sys

import numpy as np

C = 299.792458                      # speed of light, um*THz
PATH_DIFFERENCE = 600e3             # um; the photocurrent fringes repeat every C/600 mm = 0.5 GHz
FREQUENCY = np.arange(0.2, 1.0, 0.00004)    # THz, steps of 0.04 GHz as in the real scans

THICKNESS = 500.0                   # um, all slabs
INDEX = 3.0 + 0.010j                # low-loss slab
EPS_L, TAND = 9.0, 0.010            # lattice of the conductive slabs
SIGMAS = (5, 10, 20, 50, 100)       # S/m
FILM_THICKNESS = 0.02               # um
FILM_SIGMAS = (500000, 750000, 1000000)     # S/m: the first is "before", the last is "after"
PUMP_POWERS = (0.1, 0.13, 0.16, 0.2, 0.25, 0.32, 0.4, 0.5, 0.63, 0.8,       # W
               1, 1.3, 1.6, 2, 2.5, 3.2, 4, 5, 6.3, 8, 10)


def transfer_matrix(f, layers):
    """Field reflection and transmission of a stack of layers in air at normal incidence.

    layers = [(index N, thickness in um), ...], f in THz. Each layer has a 2x2 matrix that connects
    the E and H fields at its two faces; the matrix of the stack is their product.
    """
    k0 = 2 * np.pi * f / C
    stack = np.eye(2)
    for N, d in layers:
        q = N * k0 * d
        layer = np.array([[np.cos(q), -1j * np.sin(q) / N], [-1j * N * np.sin(q), np.cos(q)]])
        stack = stack @ np.moveaxis(layer, -1, 0)           # one 2x2 matrix per frequency
    front, back = stack.sum(axis=-1).T                      # E and H at the front face for E = H = 1 behind
    return (front - back) / (front + back), 2 / (front + back)


def relative_to_air(f, layers):
    """Transmission divided by that of the same length of air, which is what two scans give."""
    _, t = transfer_matrix(f, layers)
    return t * np.exp(-2j * np.pi * f * sum(d for _, d in layers) / C)


def conductive_index(f, eps_l, tand, sigma, mobility=100.0):
    """Index of a material with free electrons (Drude model): sigma in S/m, mobility in cm^2/Vs."""
    w = 2 * np.pi * f * 1e12
    tau = mobility * 1e-4 * 0.28 * 9.1093837e-31 / 1.602176634e-19
    plasma_squared = sigma / (8.8541878128e-12 * tau)
    return np.sqrt(eps_l * (1 + 1j * tand) - plasma_squared / (w**2 + 1j * w / tau))


def photocurrent(f, t, rng):
    """Photocurrent (nA) behind a sample with transmission t. It oscillates with the path difference and
    its height follows the THz field. Noise: 5 % of the height plus 0.03 nA, similar to real scans."""
    height = 20 * np.exp(-2 * f) * np.abs(t)
    signal = height * np.cos(2 * np.pi * f * PATH_DIFFERENCE / C + np.angle(t))
    return signal + rng.normal(size=f.size) * (0.05 * height + 0.03)


def write_scan(path, f, current):
    np.savetxt(path, np.column_stack([f * 1000, current]), fmt='%.3f', delimiter='\t', newline='\r\n',
               header='Frequency (GHz)\tTHz Photocurrent (nA)', comments='')


def write_scans(folder, seed=1):
    """The air scan, the low-loss slab and the conductive slabs."""
    os.makedirs(folder, exist_ok=True)
    rng = np.random.default_rng(seed)
    f = FREQUENCY
    write_scan(f'{folder}/air.txt', f, photocurrent(f, np.ones_like(f), rng))

    slab = photocurrent(f, relative_to_air(f, [(INDEX, THICKNESS)]), rng)
    write_scan(f'{folder}/slab.txt', f[::-1], slab[::-1])   # high to low frequency, as some real scans

    for sigma in SIGMAS:
        t = relative_to_air(f, [(conductive_index(f, EPS_L, TAND, sigma), THICKNESS)])
        write_scan(f'{folder}/conductive_{sigma}.txt', f, photocurrent(f, t, rng))


def write_film(folder, seed=2):
    """Scans before and after a conductivity change, and a conductivity sweep like an HFSS export."""
    os.makedirs(folder, exist_ok=True)
    rng = np.random.default_rng(seed)

    def transmission(f, sigma):
        film = conductive_index(f, 4.0, 0, sigma)
        return relative_to_air(f, [(film, FILM_THICKNESS), (INDEX, THICKNESS)])

    for name, sigma in (('before', FILM_SIGMAS[0]), ('after', FILM_SIGMAS[-1])):
        current = photocurrent(FREQUENCY, transmission(FREQUENCY, sigma), rng)
        write_scan(f'{folder}/film_{name}.txt', FREQUENCY, current)
    grid = np.arange(0.2, 1.0005, 0.001)
    sweep = [np.column_stack([np.full(grid.size, sigma), grid, np.abs(transmission(grid, sigma))])
             for sigma in FILM_SIGMAS]
    np.savetxt(f'{folder}/film_sweep.csv', np.vstack(sweep), fmt='%.6g', delimiter=',',
               header='"sigma [S/m]","Freq [THz]","mag(t) []"', comments='')


def write_photocurrent(folder, seed=3):
    """Current against time, one file per pump power. The photocurrent grows with P up to 1 W and with
    sqrt(P) above, on 1 nA of dark current. Every trace first rises; the noise is 2 %."""
    os.makedirs(folder, exist_ok=True)
    rng = np.random.default_rng(seed)
    time = np.arange(0, 60, 0.5)                            # s
    for power in (0, *PUMP_POWERS):
        settled = 1e-9 + 1e-7 * (power if power < 1 else np.sqrt(power))
        current = settled * (1 - np.exp(-time / 3)) * (1 + 0.02 * rng.normal(size=time.size))
        name = f'{1000 * power:g}mW' if power < 1 else f'{power:g}W'.replace('.', '_')
        rows = [f'{i:.6e},Amp DC,{t:.1f}\n' for i, t in zip(current, time)]
        with open(f"{folder}/{name if power else 'no-laser'}.csv", 'w') as file:
            file.write('Synthetic trace\nReading,Unit,Relative Time\n' + ''.join(rows))


if __name__ == '__main__':
    target = sys.argv[1] if len(sys.argv) > 1 else 'synthetic'
    write_scans(target)
    write_film(target)
    write_photocurrent(f'{target}/photocurrent')
    print('synthetic scans written to', target)
