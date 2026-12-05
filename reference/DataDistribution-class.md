# Data distributions

`DataDistribution` is an abstract class used to represent the
distribution of a sufficient statistic `x` given a sample size `n` and a
single parameter value `theta`.

## Arguments

- x:

  outcome

- n:

  sample size

- theta:

  distribution parameter

- ...:

  further optional arguments

## Details

This abstraction layer allows the representation of t-distributions
(unknown variance), normal distribution (known variance), and normal
approximation of a binary endpoint. Currently, the implemented versions
are
[`Normal-class`](https://optad.github.io/adoptr/reference/NormalDataDistribution-class.md),
[`Binomial-class`](https://optad.github.io/adoptr/reference/BinomialDataDistribution-class.md),
[`Student-class`](https://optad.github.io/adoptr/reference/StudentDataDistribution-class.md),
[`Survival-class`](https://optad.github.io/adoptr/reference/SurvivalDataDistribution-class.md),
[`ChiSquared-class`](https://optad.github.io/adoptr/reference/ChiSquaredDataDistribution-class.md)
(including
[`Pearson2xK-class`](https://optad.github.io/adoptr/reference/Pearson2xK-class.md)
and
[`ZSquared-class`](https://optad.github.io/adoptr/reference/ZSquared-class.md))
and
[`ANOVA-class`](https://optad.github.io/adoptr/reference/ANOVA-class.md)
/
[`NestedModels-class`](https://optad.github.io/adoptr/reference/NestedModels-class.md).

The logical option `two_armed` allows to decide whether a one-arm or a
two-arm (the default) design should be computed. In the case of a
two-arm design all sample sizes are per group.

Note for own implementations: the methods
`probability_density_function`, `cumulative_distribution_function` and
`quantile` are evaluated on whole grids of `x`, `n` and `theta` (vectors
of equal length) in the optimization routines, so they have to be
vectorized in all three arguments.

## Slots

- `two_armed`:

  Logical that indicates if a two-arm design is assumed.

## Examples

``` r
normaldist   <- Normal(two_armed = FALSE)
binomialdist <- Binomial(rate_control = .25, two_armed = TRUE)
```
