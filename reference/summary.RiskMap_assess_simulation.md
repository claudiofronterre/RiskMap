# Summarize Simulation Results

Averages the measures of an assessment from
[`assess_simulation()`](https://claudiofronterre.github.io/RiskMap/reference/assess_simulation.md)
over the simulations, with their Monte Carlo standard errors, and
compares each model with a reference model over the simulations where
both have a result.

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

- `classify`: for each model, `classify_res`, the average sensitivity,
  specificity, PPV, NPV and CC by category across simulations,
  `n_valid`, the number of simulations with a defined value of each
  metric, `n_sim`, and `cc_summary`, the mean, standard deviation and
  2.5% and 97.5% quantiles of the overall proportion of correct
  classification.

It also holds `reference`, `n_sim`, the number of simulations,
`n_units`, the number of locations and of areas assessed, `level`, the
level of the prediction intervals, and `fits`, the number of model fits
(`n`), of failed fits (`failed`) and of fits with warnings (`warned`).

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
