# Command-line reference

The programs do not currently validate the number or range of command-line arguments. Supply all positional arguments in the documented order.

## Deterministic model

```text
deterministic_model SEED H MAXTIME INTERVAL DELTA_T EPSILON KAPPA ALPHA \
  CONST_REV GAMMA IOTA F_CONST MODEL_TYPE DILUTION_TYPE SIM_TYPE \
  [PARAM_START PARAM_END PARAM_INCREMENT]
```

`PARAM_START`, `PARAM_END`, and `PARAM_INCREMENT` are required when `SIM_TYPE >= 1`.

Model flags in the source:

- `MODEL_TYPE=0`: one-step, first-order model
- `MODEL_TYPE=1`: one-step model
- `MODEL_TYPE=2`: two-step model
- `MODEL_TYPE=4`: Azoarcus model

Dilution flags:

- `DILUTION_TYPE=1`: serial dilution
- `DILUTION_TYPE=2`: growth–division dynamics

Simulation flags implemented in `main`:

- `SIM_TYPE=0`: time course
- `SIM_TYPE=1`: bifurcation diagram
- `SIM_TYPE=2`: nullclines
- `SIM_TYPE=3`: critical cycle duration

Example smoke-test command:

```bash
bin/deterministic_model 1 1e-5 0.001 0.0002 0.0005 \
  0.01 1 1 0 0 0 0.1 1 1 0
```

## Single-compartment stochastic model

```text
stochastic_model SEED VOLUME DELTA_T NSTEPS EPSILON KAPPA F_CONST GAMMA SIM_TYPE
```

Modes:

- `SIM_TYPE=0`: time series
- `SIM_TYPE=1`: transition-time analysis
- `SIM_TYPE=2`: stationary-distribution/histogram scan


## Wright–Fisher-like population model

```text
WF_simulation SEED VOLUME DELTA_T NSTEPS NCELLS EPSILON KAPPA F_CONST GAMMA SIM_TYPE
```

Modes:

- `SIM_TYPE=0`: population time series
- `SIM_TYPE=1`: transition-time analysis

For mode 0, the output columns are:

```text
generation  X1_dominant  X2_dominant  intermediate
```

The supplied source uses a hard-coded offspring schedule:

- generations 0–49: all parents produce 3 daughters;
- generations 50–99: parents with `n1 > n2` produce 5 daughters, and the others produce 3;
- generation 100 onward: parents with `n2 > n1` produce 5 daughters, and the others produce 3.

## Moran-like population model

```text
moran_simulation SEED VOLUME DELTA_T NSTEPS OUTPUT_INTERVAL NCELLS \
  EPSILON KAPPA F_CONST IOTA SIM_TYPE
```

Modes:

- `SIM_TYPE=0`: population time series
- `SIM_TYPE=1`: transition-time analysis

The time-series output includes time, counts of compositional classes, and selected state variables for dividing/replaced compartments.
