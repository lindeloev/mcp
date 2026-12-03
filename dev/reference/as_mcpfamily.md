# Convert a Family to an mcpfamily

**\[experimental\]**

## Usage

``` r
as_mcpfamily(x)
```

## Arguments

- x:

  A family supported by
  [`mcp()`](https://lindeloev.github.io/mcp/dev/reference/mcp.md), e.g.,
  [`gaussian()`](https://rdrr.io/r/stats/family.html),
  `binomial(link = "probit")`, or
  [`poisson()`](https://rdrr.io/r/stats/family.html). An `mcpfamily`,
  e.g., from
  [`negbinomial()`](https://lindeloev.github.io/mcp/dev/reference/negbinomial.md)
  or
  [`mcpfamily()`](https://lindeloev.github.io/mcp/dev/reference/mcpfamily.md),
  is returned as is.

## Value

An `mcpfamily` object.

## Details

Get the
[`mcpfamily()`](https://lindeloev.github.io/mcp/dev/reference/mcpfamily.md)
that [`mcp()`](https://lindeloev.github.io/mcp/dev/reference/mcp.md)
uses for a family, e.g., to inspect it or to build a custom family from
it using
[`update.mcpfamily()`](https://lindeloev.github.io/mcp/dev/reference/update.mcpfamily.md).

## Examples

``` r
gauss = as_mcpfamily(gaussian())
gauss$default_prior  # Default priors of the gaussian family
#> # A tibble: 7 × 6
#>   dpar  par_type  prior                                             group_sd_prior                                                   description                                                condition   
#>   <chr> <chr>     <chr>                                             <chr>                                                            <chr>                                                      <chr>       
#> 1 mu    Intercept dnorm(mean(.y - .offset), 2.5 * sd(.y - .offset)) dt(0, max(2.5, round(mad(.y), 1)), 3) T(0, )                     Mean intercept (rstanarm default)                          always      
#> 2 mu    dummy     dnorm(0, 2.5 * sd(.y) / predictor_scale())        dt(0, max(2.5, round(mad(.y), 1)), 3) T(0, )                     Autoscaled mean contrast (rstanarm default)                always      
#> 3 mu    slope     dnorm(0, 2.5 * sd(.y) / predictor_scale())        dt(0, max(2.5, round(mad(.y), 1)) / predictor_scale(), 3) T(0, ) Autoscaled mean coefficient (rstanarm default)             always      
#> 4 sigma Intercept dt(0, max(2.5, round(mad(.y), 1)), 3) T(0, )      dt(0, max(2.5, round(mad(.y), 1)), 3) T(0, )                     Positive residual SD calibrated on the response scale      not_included
#> 5 sigma Intercept dt(0, 2.5, 3)                                     dt(0, 2.5, 3) T(0, )                                             Weakly regularizing log-SD intercept                       included    
#> 6 sigma dummy     dt(0, 2.5, 3)                                     dt(0, 2.5, 3) T(0, )                                             Regularizing log-SD contrast                               always      
#> 7 sigma slope     dt(0, 2.5 / predictor_scale(), 3)                 dt(0, 2.5 / predictor_scale(), 3) T(0, )                         Regularizing log-SD coefficient scaled by the predictor SD always      
```
