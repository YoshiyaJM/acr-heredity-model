# Autocatalytic Systems in Growing and Dividing Compartments

C++ source code, numerical inputs, and gnuplot scripts accompanying the manuscript **“Conditions for Darwinian Evolution in Compartmentalized Autocatalytic Reaction Networks.”**

The repository contains deterministic and stochastic models used to study compositional heredity, growth–division protocols, stochastic variation, and differential reproduction in compartmentalized autocatalytic chemical systems.

## Code inventory

- `src/deterministic_model.cpp` — adaptive Runge–Kutta integration of deterministic reaction and dilution dynamics; supports time courses, bifurcation scans, nullclines, and critical-dilution calculations.
- `src/stochastic_model.cpp` — Gillespie model for a single compartment under repeated dilution cycles.
- `src/WF_simulation.cpp` — Wright–Fisher-like fixed-population model: parents generate composition-dependent numbers of daughters, molecules are partitioned among daughters, all daughters are pooled, and `N` daughters are sampled without replacement.
- `src/moran_simulation.cpp` — Moran-like continuous population model with intracellular stochastic reaction dynamics, compartment growth, division, and population replacement.

## Requirements

- GNU-compatible C++ compiler with GNU C++17 support
- `gnuplot` with PostScript/EPS support for regenerating the archived figures

## Quick start

Compile all four programs:

```bash
make
```

This creates:

```text
bin/deterministic_model
bin/stochastic_model
bin/WF_simulation
bin/moran_simulation
```

Run short smoke tests:

```bash
bash scripts/smoke_test.sh
```

Generated output is written to `output/`.

## Usage

All programs read positional command-line arguments and write numerical output to standard output. Redirect output to a file, for example:

```bash
mkdir -p output
bin/WF_simulation 1 1000 1.1 150 1000 0.333333333333 8 0.998738312 0 0 \
  > output/WF_example.txt
```

Argument definitions and mode flags are documented in [`docs/command_line_reference.md`](docs/command_line_reference.md). The Wright–Fisher-like population update is described in [`docs/WF_model.md`](docs/WF_model.md).

## Figure generation

The repository includes the gnuplot scripts and archived numerical inputs used for the main and supplementary figures under [`plotting/`](plotting/). A figure–script index is provided in [`docs/figure_scripts.md`](docs/figure_scripts.md).

Run an individual script from its own directory, for example:

```bash
cd plotting/Fig123_generation
gnuplot hrdty.plt
```

The scripts generate EPS files in their own directories. Generated EPS/PDF/PNG/SVG files are ignored by Git.

Some figure-specific parameter sweeps, offspring schedules, and mode selections remain defined directly in the C++ sources rather than exposed as command-line options. The archived numerical inputs are included so that the submitted figures can be regenerated from the supplied plotting scripts; the repository is not yet a single-command reconstruction of every historical data-generation run.

## Validation status

All four C++ programs compile with GNU C++17 and pass the included short smoke tests. The gnuplot scripts require a local gnuplot installation and should be run from their respective directories.

## Citation

Citation metadata are provided in `CITATION.cff`. For a manuscript or publication, cite the version-specific archived software release DOI (for example, a Zenodo DOI), rather than only the mutable GitHub URL. The journal article DOI should be added only after it has been assigned by the journal.

## License

The code in this repository is released under the MIT License.

## Contact

Yoshiya J. Matsubara
