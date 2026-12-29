# Galactica

Galactica is a multiphase chemical evolution model for spiral galaxies. Its code solves a system of first-order integro-differential equations for the chemical evolution of a spiral galaxy, assuming an analytical star formation (SF) law, an initial mass function (IMF), stellar lifetimes and nucleosynthetic yields.

[![License](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/xuanxu/galactica/blob/master/LICENSE)
[![Current status](https://img.shields.io/badge/current%20status-exploratory%2Fpre--alpha-red.svg)](https://github.com/xuanxu/galactica/)

## Radial output

Run `python -m galactica.model --output-dir results` to write one CSV per
integer radius from 1 to 16 kpc (`R01.csv` through `R16.csv`). Existing files
with these names are replaced. Each row contains time in Gyr, the nine mass
components in solar masses, and the halo and disk star formation rates.

Each radius is an independent run with the same initial masses. Radius enters
the halo star formation factors through the ring volume. These outputs do not
partition the initial mass between rings and should not be summed.
Omit `--output-dir` to plot the configured region (8 kpc by default).
