# CW-THz Transmission Analysis

[![tests](https://github.com/Shadi-Mirmohammadi/thz-transmission-analysis/actions/workflows/tests.yml/badge.svg)](https://github.com/Shadi-Mirmohammadi/thz-transmission-analysis/actions/workflows/tests.yml)

Python and MATLAB scripts that turn continuous-wave (photomixing) THz scans into transmission, refractive index, permittivity and conductivity between 0.2 and 1 THz. I use them for β-Ga₂O₃ slabs and for the ITO resonator arrays I fabricated on β-Ga₂O₃ ([project page](https://shadi-mirmohammadi.github.io/projects/thz-metasurface/)). On synthetic scans the fits return the known conductivity within 1% between 5 and 100 S/m.

![Synthetic scans, the two fits, and fitted against known conductivity](figures/synthetic_recovery.png)

*Synthetic scans with known values, and what the fits return. (a) Photocurrent without and with a slab. (b) Low-loss slab: index, extinction and thickness are all fitted. (c) Slab with 20 S/m: permittivity and conductivity are fitted. (d) Slabs from 5 to 100 S/m.*

## Run it

```
git clone https://github.com/Shadi-Mirmohammadi/thz-transmission-analysis
cd thz-transmission-analysis
pip install -r requirements.txt
python check_synthetic.py
```

The measurement data is not included. The last command writes synthetic scans in the text format of the spectrometer, fits them, draws the figure above and prints the known and the fitted values:

```
low-loss slab         known   fitted
  n at 0.6 THz        3.000    3.007
  kappa at 0.6 THz   0.0100   0.0094
  thickness (um)      500.0    498.7
conductive slabs, known eps_L = 9
  known sigma (S/m)   fitted sigma      fitted eps_L
                  5    4.98 +- 0.03    8.998 +- 0.002
                 10    9.96 +- 0.03    8.998 +- 0.002
                 20   19.98 +- 0.03    8.996 +- 0.002
                 50   49.91 +- 0.05    8.998 +- 0.003
                100   99.31 +- 0.19    8.984 +- 0.007
```

The scans come from a transfer matrix, written separately from the slab formula that the fits use. The thickness guess for the low-loss slab is 10% too high on purpose.

## How it works

The photocurrent oscillates with frequency because the two arms of the setup differ in length by ΔL: I(f) = A(f) cos(2πf ΔL/c + φ). Its height A follows the THz field, so the ratio of the heights with and without the sample is the field transmission |t|. The shift of the fringes is the phase of t.

The fits compare this with a slab in air, with all echoes included (index N = n + iκ, thickness d, relative to the same length of air):

```math
t = \frac{(1-r^2)\,p}{1-r^2p^2}\,e^{-ik_0d}, \qquad r=\frac{N-1}{N+1}, \quad p=e^{iNk_0d}, \quad k_0=\frac{2\pi f}{c}
```

- Low-loss slab (`slabfit.py`): the spacing of the transmission maxima, c/(2·n·d), gives n·d, and the depth of the fringes separates n from d. The fit gives n(f), κ(f) and d.
- Conductive slab (`slab_drude_fit.py`): the echoes are weak, so the thickness is given, and the envelope and the phase are fitted together with ε = ε_L(1 + i tan δ) + iσ₀/(ωε₀(1 − iωτ)). The errors come from repeating the fit ten times, each time without one tenth of the band.

## Files

| File | What it does |
|---|---|
| `slabfit.py` | Low-loss slab: n(f), κ(f) and thickness. |
| `slab_drude_fit.py`, `plot_slab_fits.py` | Conductive slab: lattice permittivity, conductivity, carrier density for an assumed mobility, κ and absorption coefficient. The second script draws several fits and lower limits for samples that are too opaque to fit. |
| `eps_models.py`, `plot_eps_models.py` | Bare β-Ga₂O₃ slab of known thickness: four forms of ε′(f), one of them from the phonon model of Schubert et al., Phys. Rev. B 93, 125209 (2016), and a figure with literature values. |
| `thz_common.py` | Shared by the Python scripts: reading scans, envelope and phase, slab formula. |
| `make_synthetic_scans.py`, `check_synthetic.py` | The synthetic scans and the check above. |
| `Plot_THz_Transmission.m` | Transmission of a sample from its scan and an air reference. |
| `compare_device_hfss.m` | Patterned sample before and after annealing against an HFSS conductivity sweep. |
| `photocurrent_vs_power.m` | Photocurrent against pump power: baseline, settled current, log-log slope of each power range. |
| `envelope_ratio.m`, `save_figure.m` | Shared by the MATLAB scripts. |

## With measured scans

Scans are text files with the header line `Frequency (GHz)	THz Photocurrent (nA)` and two columns. HFSS results are CSV exports.

```
python slabfit.py air.txt sample.txt 705 fit.png
python slab_drude_fit.py air.txt sample.txt 650 out --band 0.35-0.95
python plot_slab_fits.py slab_figure "label=out_fit.npz" --limit "label=other_fit.npz=200"
python eps_models.py air.txt bare.txt 686 out
python plot_eps_models.py out_fits.npz points.csv eps_figure
```

The number after the scans is the thickness in µm: a first guess for `slabfit.py`, the fixed value for the other two. Add `--eps 10.7 --amp-only` to `slab_drude_fit.py` if the phase drifted between the scans. `points.csv` holds literature values of ε′ read from a published figure (`f_THz,eps1_c,eps1_a`).

The MATLAB scripts need the Signal Processing Toolbox. File names and settings are at the top of each script and point to the synthetic files that `python make_synthetic_scans.py` writes.

## Limits

The numbers are from synthetic scans of a 0.5 mm slab.

- n·d is known to about 0.03%, but n and d separately only to 0.2%, because they depend on the depth of the fringes. If the THz power drifts so that the sample scan is 2% too low, n comes out 1.7% too high and d 1.7% too low, with the same residual.
- On a short scan (300 to 650 GHz) the fit can end in a neighboring solution if the thickness guess is 20% off.
- A path drift between the two scans is read as permittivity: 50 µm turns ε_L = 9.0 into 9.5. The conductivity from the envelope alone does not change.
- The errors of `slab_drude_fit.py` leave out what is given to it. A thickness error of 1% changes ε_L by 1.5%, and an error of 0.005 in the assumed tan δ changes σ₀ by 1.5 S/m.
- At a mobility near 100 cm²/Vs the conductivity hardly changes below 1 THz, so carrier density and mobility cannot be separated. σ₀ is fitted, and the density follows from the assumed mobility.
- Where the signal reaches the noise, |t| comes out too high. In a strongly absorbing slab σ₀ is then too low and only a lower limit. `slab_drude_fit.py` prints a warning; `slabfit.py` does not check this. Just before the warning appears, σ₀ is already about 1% too low, which is more than the printed error (99.31 ± 0.19 for 100 S/m above).
- A small rms alone does not show that a model is right. In strongly absorbing slabs the fringes are weak and a flat line comes close, so the scripts print the rms of a flat line next to that of the fit.

## Tests

`pytest` checks the slab formula against the transfer matrix, the lossless maxima and minima, a thin conducting film and the skin depth. It checks the envelope and the phase on known signals, the phonon parameters against other values in the same paper, and that the fits return the known values of the synthetic scans.
