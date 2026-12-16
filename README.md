[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-dark-latest.png#gh-dark-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-Finance-OosterleeGrzelakBookEulerConvergenceGBMExample#gh-dark-mode-only)
[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-light-latest.png#gh-light-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-Finance-OosterleeGrzelakBookEulerConvergenceGBMExample#gh-light-mode-only)

# Euler Scheme for Geometric Brownian Motion from the Oosterlee-Grzelak Book

The Euler-Maruyama scheme for geometric Brownian motion (GBM), applied to the price of an asset at maturity and to European call and put option payoffs.

## Overview

Modeling the price evolution of a financial instrument in the presence of fluctuating market conditions is a critical task for financial institutions. This application implements the Euler-Maruyama scheme for the stochastic differential equation (SDE) for a geometric Brownian motion process, adapted to C from the Python code[^1] that accompanies the Oosterlee-Grzelak book[^2].

A Monte Carlo solution of the GBM SDE typically simulates thousands to hundreds of thousands of paths, each over a number of time steps: 252 steps for the trading days in a year, or a single step for models that permit that simplification. When running on the Signaloid UxHw® acceleration platform, the kernel replaces the sample drawn for each path with a direct computation on a representation of the probability distribution across paths. A single pass over the time steps then gives the same kind of distribution as the Monte Carlo simulation over all of its paths.

The application models the asset under the **risk-neutral measure**: the drift of the asset is the risk-free rate, and option payoffs are discounted at the same rate.

### Features

This application calculates:
- **Stock price at maturity**: The distribution of the asset price at the end of a 252-step daily Euler path over one year.
- **European call option payoff**: The discounted payoff `max(S - K, 0)` of a call with strike `K`, from a single Euler step to maturity.
- **European put option payoff**: The discounted payoff `max(K - S, 0)` of a put with strike `K`, from a single Euler step to maturity.

## Getting started

### Cloning the repository

The correct way to clone this repository to get the submodules is:
```sh
git clone --recursive git@github.com:signaloid/Signaloid-Demo-Finance-OosterleeGrzelakBookEulerConvergenceGBMExample.git
```

If you forgot to clone with `--recursive` and end up with empty submodule directories, you can remedy this with:
```sh
git submodule update --init
```

## Running on Signaloid Cloud Developer Platform

To run this application on the [Signaloid Cloud Developer Platform](https://signaloid.io), you need a Signaloid account. You can sign up using [this link](https://get.signaloid.io).

Once you have an account, click the "add to signaloid.io" button at the top of this README to connect this repository to the platform and run the application.

### Choosing a core

The default core, a Mercury core, gives correct results for every output. The results below were checked against a native Monte Carlo reference with 100,000 samples and against the closed-form values in [Expected results](#expected-results):

| Core type | Outputs it supports |
|---|---|
| Mercury | All. The default, and the only core type that gives a correct `-S 0`. |
| Rome, Athens | `-S 1` and `-S 2`, the call and put payoffs, which use a single time step. Not suitable for `-S 0`: over the 252 steps of the daily path, the variance of the stock price comes out about 19 percent low with no dependency tracking, and the mean diverges with basic dependency tracking. |

Use a Mercury core whenever you select `-S 0` or all outputs (`-S 3`, the default). At precision 32, the Mercury call and put prices are within about 1 percent of the closed-form values. A Mercury core is slower than a Rome or Athens core, and at precision 32 a Rome core matches the closed-form call and put prices to four significant figures, so for the option payoffs alone a Rome or Athens core is the better choice.

## Running locally

You can compile and run this application locally as a native Monte Carlo implementation, using the GNU Scientific Library (GSL)[^3] to generate samples.

### Prerequisites

The native build needs GNU Make, a C compiler, and GSL.

On Linux (Debian/Ubuntu):
```bash
sudo apt-get install -y build-essential libgsl-dev
```

On macOS, install the Xcode Command Line Tools and then install GSL with [Homebrew](https://brew.sh):
```bash
xcode-select --install
brew install gsl
```

The top-level `Makefile` detects the GSL install location on macOS, covering Homebrew on Apple Silicon (`/opt/homebrew`), Homebrew on Intel (`/usr/local`) and MacPorts (`/opt/local`).

### Compilation

From the repository root:
```bash
make local-build
```

This builds the native Monte Carlo executable `demo-native-mc` at the repository root, against the UxHw compatibility shim in `submodules/compat`. Run `make clean` to remove the build artifacts.

### Execution

Run in Monte Carlo mode with 100,000 iterations for the stock price at maturity:
```bash
./demo-native-mc -S 0 -M 100000
```

The results are in `data.out`.
The first line has the execution time in microseconds.
The next lines have the 100,000 output samples.
Monte Carlo mode needs a single output (`-S 0` to `-S 2`).

> **Note:** Without `-M`, the native build evaluates each output once, with a *single sample* from the compatibility layer, so each output is one sample. The distributional result comes from running on the Signaloid platform. Use Monte Carlo mode (`-M N`) for a representative native result.

## Command-line options

| Short | Long | Type | Default | Description |
|-------|------|------|---------|-------------|
| `-S` | `--select-output` | int | 3 | Select an output, 0 to 2, or 3 for all outputs. See [Outputs](#outputs) |
| `-o` | `--output` | string | - | Write the outputs to a CSV file. Not supported with `-M` |
| `-M` | `--multiple-executions` | int | 1 | Number of Monte Carlo iterations (only needed for local execution) |
| `-T` | `--time` | flag | false | Print the execution time of the kernel |
| `-j` | `--json` | flag | false | Print the outputs in JSON format |
| `-h` | `--help` | flag | false | Display the help message |
| | `--rate`, `--risk-free-rate` | double | 0.06 | Risk-free rate, annualized. It is the drift of the asset and the discount rate of the payoffs |
| | `--initial-value`, `--initial-portfolio-value` | double | 100.0 | Initial asset price |
| | `--volatility`, `--periodic-volatility` | double | 0.3 | Volatility, annualized |
| | `--strike`, `--strike-price` | double | 100.0 | Strike price of the options |
| | `--maturity-time`, `--maturity-time-years` | double | 1.0 | Time to maturity, in years |
| | `--frequency`, `--frequency-index` | int | 0 | Time step of the `-S 0` path: 0 for daily (252 steps per year), 1 for monthly (12 steps per year), 2 for yearly (1 step per year) |

**Note**: When running on Signaloid's platform, do not set `-M`. The platform's distribution arithmetic gives the output distributions in a single execution.

## Outputs

| `-S` | Output | Type | Description |
|------|--------|------|-------------|
| 0 | Stock price at maturity | Distribution | The asset price at the end of the Euler path, with the time step set by `--frequency` (daily by default). |
| 1 | Call option payoff | Distribution | The discounted European call payoff, `exp(-rT) max(S - K, 0)`, with `S` from a single Euler step to maturity. |
| 2 | Put option payoff | Distribution | The discounted European put payoff, `exp(-rT) max(K - S, 0)`, with `S` from a single Euler step to maturity. |
| 3 | All outputs (default) | | |

## Model

### Price dynamics

Under the risk-neutral measure, the asset price $S_t$ follows

$$dS_t = r S_t\, dt + \sigma S_t\, dW_t$$

with risk-free rate $r$, volatility $\sigma$ and Brownian motion $W_t$.

### Discrete time steps

The application divides the time to maturity $T$ into $N$ steps of length $\Delta t = T / N$ and advances the price with the Euler-Maruyama update

$$S_{i+1} = S_i + r S_i\, \Delta t + \sigma S_i \sqrt{\Delta t}\, Z_i, \qquad Z_i \sim \mathcal{N}(0, 1)$$

with independent standard normal increments $Z_i$. Unlike the exact solution of the SDE, this update can take a price below zero when the step is large. The application absorbs such a price at zero, the standard remedy, so a path that reaches zero stays there.

The stock price at maturity, `-S 0`, uses $N = 252$ daily steps over one year by default. The option payoffs, `-S 1` and `-S 2`, use a single step, $N = 1$, as in the original code.

### Option payoffs

The discounted payoffs of a European call and put with strike $K$ are

$$C = e^{-rT} \max(S_T - K, 0), \qquad P = e^{-rT} \max(K - S_T, 0)$$

The option price is the mean of each payoff distribution. The distribution itself shows what a mean alone hides: the probability mass at zero, where the option expires out of the money, and the spread of the payoff when it does not.

## Implementation details

### One path, two backends

`kernel.c` holds the Euler path, `eulerConvergenceGBMSinglePath()`, written once against the UxHw API, and the `calculateOutputUxHw()` and `calculateOutputMonteCarlo()` entry points that dispatch on the selected output:

- **Distributional** (Signaloid platform, `euler-convergence-GBM-uxhw.c`): `UxHwDoubleGaussDist()` returns the full standard normal distribution, so a single path gives the distribution of the price across all paths.
- **Monte Carlo** (native build, `euler-convergence-GBM-monte-carlo.c`): `UxHwDoubleGaussDist()` returns one sample from the GSL compatibility layer, so the kernel runs the path once per iteration.

### Payoffs and absorption on a distribution

On a distribution, a plain `fmax()` does not compute `max(x, 0)`. The distributional kernel instead takes the probability $p$ that $x$ is above zero with `UxHwDoubleProbabilityGT()`, restricts $x$ to its positive support with `UxHwDoubleLimitDistributionSupport()`, and mixes the result with a point mass at zero of weight $1 - p$ using `UxHwDoubleMixture()`. The option payoffs and the absorption at zero of the Euler step both use this pattern. When no part of the distribution is above zero, the result is zero.

Each Euler step draws a fresh, independent increment, so the kernel continues from an independent copy of the price, `UxHwDoubleGetIndependentCopy()`. The Monte Carlo kernel uses `fmax()` on each sample.

## Expected results

Native Monte Carlo, 100,000 iterations, `GSL_RNG_SEED=1`, default parameters:

| `-S` | Output | Mean | Variance | Closed-form mean | Closed-form variance |
|------|--------|------|----------|------------------|----------------------|
| 0 | Stock price at maturity | 106.29 | 1061.0 | 106.18 | 1061.1 |
| 1 | Call option payoff | 14.31 | 339.9 | 14.32 | |
| 2 | Put option payoff | 8.634 | 210.2 | 8.671 | |

The closed-form values are those of the Euler scheme itself. With 252 steps, the mean is $S_0 (1 + r \Delta t)^N$, and the variance follows from the second moment $S_0^2 \left( (1 + r \Delta t)^2 + \sigma^2 \Delta t \right)^N$. For one step, the price $S_T = S_0 (1 + rT + \sigma\sqrt{T} Z)$ is Gaussian, and the call and put prices follow from the Gaussian partial expectation. The 252-step Euler values are within 0.1 percent of the exact GBM values $S_0 e^{rT} = 106.18$ and $S_0^2 e^{2rT}(e^{\sigma^2 T} - 1) = 1061.8$.

## Repository structure

```
.
├── README.md                                # This file
├── Makefile                                 # Native Monte Carlo build (make local-build)
├── signaloid.yaml                           # Signaloid platform configuration
├── inputs/                                  # No input files; see the README
├── src/
│   ├── main.c                               # Entry point and output handling
│   ├── kernel.c                             # Euler path and per-output dispatch
│   ├── euler-convergence-GBM-uxhw.c         # Distributional payoffs (one pass)
│   ├── euler-convergence-GBM-monte-carlo.c  # Monte Carlo paths and payoffs
│   ├── utilities.c                          # Command-line parsing
│   └── config.mk                            # Source list for the Signaloid build
└── submodules/
    ├── common/                              # Command-line parsing and output routines
    └── compat/                              # UxHw compatibility layer for native builds
```

## References

[^1]: L. A. Grzelak, QuantFinanceBook, Python code for Chapter 9, [`Fig09_07.py`](https://github.com/LechGrzelak/QuantFinanceBook/blob/master/PythonCodes/Chapter%2009/Fig09_07.py#L22) (`GeneratePathsGBMEuler`).

[^2]: C. W. Oosterlee and L. A. Grzelak, *Mathematical Modeling and Computation in Finance: With Exercises and Python and MATLAB Computer Codes*, World Scientific Publishing, 2019. [Google Books](https://books.google.com/books?id=TsPKDwAAQBAJ)

[^3]: [GNU Scientific Library](https://www.gnu.org/software/gsl/)

## License

See [LICENSE](LICENSE).
