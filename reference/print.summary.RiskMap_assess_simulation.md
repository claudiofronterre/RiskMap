# Print Simulation Results

Prints the summary of an assessment from
[`assess_simulation()`](https://claudiofronterre.github.io/RiskMap/reference/assess_simulation.md).
For each spatial scale, it gives the average of each measure over the
simulations with its Monte Carlo standard error, the differences of the
other models from the reference, and the classification.

## Usage

``` r
# S3 method for class 'summary.RiskMap_assess_simulation'
print(x, ...)
```

## Arguments

- x:

  An object of class `summary.RiskMap_assess_simulation`, as returned by
  `summary.RiskMap_assess_simulation`.

- ...:

  Not used, and an error if given, so that a misspelt argument is not
  ignored.

## Value

Invisibly returns `x`.
