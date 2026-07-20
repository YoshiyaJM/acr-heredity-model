# Figure-generation scripts and data

This directory contains the gnuplot scripts and numerical data used to generate the main and supplementary figures for the manuscript.

## Directory map

- `Fig123_generation/` — scripts and data for the early main-text figures (Figs. 1--3 in the working manuscript).
- `Fig4_generation/` — stochastic trajectories, transition times, and related panels.
- `Fig5_generation/` — differential-reproduction and selection panels.
- `Fig6_generation/` — Wright--Fisher-like population panels; `250616_hrdty-moran.plt` is the newer script and `231018_hrdty-moran-2.plt` is retained as an earlier version.
- `SIFig_generation/` — general supplementary figures for reversible, asymmetric, and alternative growth--division cases.
- `SIFigAzoarcus_generation/` — supplementary Azoarcus/metabolic-network figures.

Each gnuplot script expects to be run from its own directory because input filenames are relative.

## Requirements

- gnuplot with PostScript/EPS terminal support
- Helvetica or a compatible substitute font

## Running one script

For example:

```bash
cd plotting/Fig123_generation
gnuplot hrdty.plt
```

The scripts write EPS files into the same directory. Generated figures are ignored by Git.

## Included numerical files

The extensionless files and `.txt` files are numerical inputs consumed by the gnuplot scripts. They are retained so the archived plots can be regenerated without first reconstructing every historical command used to create the data.
