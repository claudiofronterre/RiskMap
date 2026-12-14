# Summarize Simulation Results

Averages the measures of an assessment from
[`assess_simulation()`](https://claudiofronterre.github.io/RiskMap/reference/assess_simulation.md)
over the simulations, with their Monte Carlo standard errors, compares
each model with a reference model over the simulations where both have a
result, and pools the tables of the classification and of the decisions
on exceeding thresholds over the simulations.

## Usage

``` r
# S3 method for class 'RiskMap_assess_simulation'
summary(object, reference = NULL, ...)
```

## Arguments

- object:

  An object of class `RiskMap_assess_simulation`, as returned by
  `assess_simulation`.

- reference:

  The name of the model that the others are compared with. By default
  the first model.

- ...:

  Not used, and an error if given, so that a misspelt argument is not
  ignored.

## Value

A list of class `summary.RiskMap_assess_simulation` with one element per
assessed spatial scale (`location` and/or `area`), each holding:

- `measures`: a data frame with, for each model, the number of
  simulations with a result (`n`) and, for each measure, its average
  over them and its Monte Carlo standard error (for example `bias` and
  `bias_se`). The mean squared error is also given as its root (`rmse`
  and `rmse_se`).

- `differences`: when there are several models, a data frame with, for
  each model other than the reference, the number of simulations where
  both have a result (`n`), and the average difference from the
  reference of each measure with its standard error.

- `classify`: for each model, `metrics`, a data frame with the
  sensitivity, specificity, PPV and NPV of each class with their
  standard errors, `correct`, the share of units classified correctly
  with its standard error, and `n`, the number of simulations with a
  result.

- `exceedance`: for each threshold, its value (`threshold`), `brier`,
  the average Brier score of each model with its Monte Carlo standard
  error, `brier_differences`, the differences from the reference,
  `decisions`, a data frame with, for each model, true side of the
  threshold and decided class, the number of units (`count`) and their
  `share` among the units on that side with its standard error (`se`),
  and `truly_above`, with, for each model and decided class, the number
  of units given that decision and the share of them truly above.

It also holds `reference`, `n_sim`, the number of simulations,
`n_units`, the number of locations and of areas assessed, `level`, the
level of the prediction intervals, `weights`, the column that weights
the locations of areas, and `fits`, the number of model fits (`n`), of
failed fits (`failed`) and of fits with warnings (`warned`).

## Details

The Monte Carlo standard error of an average over \\n\\ simulations is
the standard deviation of the measure across them divided by
\\\sqrt{n}\\. The root mean squared error is the square root of the
average mean squared error, and its standard error is that of the
average divided by twice the root mean squared error.

A difference from the reference is the average over the simulations of
the difference between the two models' values in each simulation, with
the standard deviation of those differences divided by \\\sqrt{n}\\. The
models share the data and the random numbers of each simulation, so
their values tend to move together, and the standard error of their
difference is then smaller than the two standard errors of the averages
suggest. The difference of root mean squared errors and its standard
error, by the delta method, come from the average mean squared errors of
the two models over the same simulations.

A lower root mean squared error is better, but a difference of bias or
of coverage only gives the direction in which the model differs from the
reference. The better bias is the one nearer zero, and the better
coverage the one nearer `level`, so that a model with a bias of 0.01
against -0.02 has a positive difference and is still the less biased.

The tables of decisions and of the classification are pooled over the
simulations. The share of the units truly on one side of a threshold
that are given a decision is the number of those units over all
simulations divided by the number of units on that side, and the
sensitivity, the specificity, the PPV and the NPV of a class are pooled
in the same way. The standard error of such a share is that of a ratio
estimator, which treats the simulations as independent clusters. Unlike
an average of the shares of the simulations, a pooled share leaves out
no simulation where a share is undefined, such as one where no unit is
given a decision.
