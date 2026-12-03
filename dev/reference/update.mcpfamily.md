# Modify an mcpfamily

**\[experimental\]**

## Usage

``` r
# S3 method for class 'mcpfamily'
update(object, ...)
```

## Arguments

- object:

  An `mcpfamily`, e.g., from
  [`as_mcpfamily()`](https://lindeloev.github.io/mcp/dev/reference/as_mcpfamily.md),
  [`negbinomial()`](https://lindeloev.github.io/mcp/dev/reference/negbinomial.md),
  or
  [`mcpfamily()`](https://lindeloev.github.io/mcp/dev/reference/mcpfamily.md).

- ...:

  Named arguments of
  [`mcpfamily()`](https://lindeloev.github.io/mcp/dev/reference/mcpfamily.md)
  to change. Elements of `jags`, `r`, and `response` are merged into the
  existing lists, so `update(object, r = list(simulate = ...))` replaces
  only `r$simulate`. Use `NULL` to remove an element, e.g.,
  `update(object, r = list(cdf = NULL), garma = NULL)`. Other arguments,
  e.g., `links` and `default_prior`, are replaced as a whole.

## Value

An `mcpfamily` object.

## Details

Build a new family from an existing
[`mcpfamily()`](https://lindeloev.github.io/mcp/dev/reference/mcpfamily.md)
by changing some of its arguments. The family is rebuilt using
[`mcpfamily()`](https://lindeloev.github.io/mcp/dev/reference/mcpfamily.md),
so the result is validated like any other family.

## Examples

``` r
# A gaussian family with wider default priors on the intercept of mu
gauss = as_mcpfamily(gaussian())
default_prior = gauss$default_prior
is_intercept = default_prior$dpar == "mu" & default_prior$par_type == "Intercept"
default_prior$prior[is_intercept] = "dnorm(mean(.y), 10 * sd(.y))"
wide_gauss = update(gauss, family = "wide_gaussian", default_prior = default_prior)
```
