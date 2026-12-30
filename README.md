# Levenberg–Marquardt from Scratch

Gauss–Newton and Levenberg–Marquardt for nonlinear least squares, implemented in base R and applied to real data: how long do volatile periods last in Bitcoin?

Course project for *Elements of Mathematics*, MSc in Bioinformatics for Health Sciences (UPF, Barcelona). The full derivations and results are in [Mathematics_Report.pdf](Mathematics_Report.pdf).

![Fit, lambda and S at each iteration](btc_fit.png)

## The idea

Fitting a model `m(x; β)` to data means finding the parameters `β` that minimize the sum of squared residuals `S(β)`. When the model is not linear in `β`, this is done step by step:

- **Gauss–Newton** solves `JᵀJ h = Jᵀr` for the step `h`. It is fast, but it fails if `JᵀJ` is singular and can diverge from a poor starting point.
- **Levenberg–Marquardt** solves `(JᵀJ + λI) h = Jᵀr`. With `λ > 0` the step always exists, and the gain ratio decides whether to accept it and how to change `λ`.

## Experiments

| Script | What it does |
|---|---|
| `Experiment1.R` | Gauss–Newton on a toy example. Checks the result against `nls` and the Jacobian against finite differences. |
| `Experiment2.R` | Gauss–Newton against Levenberg–Marquardt with several fixed values of `λ`, in two cases where Gauss–Newton fails. |
| `Experiment3.R` | Levenberg–Marquardt with gain ratio on Bitcoin data, plus two corner cases: too many parameters and noisy data. |

## Main result

The model `β₁ exp(-β₂ x)` was fitted to the autocorrelation of the absolute daily returns, at lags from 1 to 60 days.

- `β₁ = 0.116` and `β₂ = 0.0217`, the same values as `nls`.
- The effect of a volatile day is weak but persistent, with a half-life of about **32 days**.
- A sum of two exponentials reduces the error by only 7.5% with twice as many parameters, and its estimates are not reliable.

This describes an average behaviour. It is not a price forecast or a trading strategy.

## How to run

Only R is needed (tested with 4.5.2), with no extra packages. From the folder of the repository:

```r
source("Experiment1.R")
source("Experiment2.R")
source("Experiment3.R")
```

Some "singular matrix" errors are printed on purpose: they show where Gauss–Newton fails.

## Data

`btc_daily.csv` contains daily closing prices from January 2020 to December 2026. It is adapted from [Bitcoin Historical Data](https://www.kaggle.com/datasets/mczielinski/bitcoin-historical-data) by Zielak (Kaggle), licensed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

Changes: the one-minute prices were reduced to the last price of each day (UTC), from 2020 onwards. The code used is commented at the top of `Experiment3.R`. `btc_daily.csv` is shared under the same license, CC BY-SA 4.0.

## Use of AI

Claude was used as a tutor, to check the text of the report from my notes and results, to suggest two of the proofs, and to write the parts of the code marked in the scripts.

## Author

Èric Vargas Riera · [GitHub](https://github.com/ericv-2)
