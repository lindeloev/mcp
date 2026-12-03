# Custom families

`mcp` ships with the [families listed
here](https://lindeloev.github.io/mcp/dev/articles/families.md),
including gaussian, binomial, Poisson, etc. These are built using
[`mcpfamily()`](https://lindeloev.github.io/mcp/dev/reference/mcpfamily.md).
This article shows how you can use
[`mcpfamily()`](https://lindeloev.github.io/mcp/dev/reference/mcpfamily.md)
to build your own response families so they work with the full `mcp`
machinery for inference, plots and predictions, hypothesis testing, etc.

We start with a minimal
[`mcpfamily()`](https://lindeloev.github.io/mcp/dev/reference/mcpfamily.md).
Then show how specifying more parts of the `mcpfamily` enables using
more `mcp` functionality. In the end, we will have covered: \*
change-point student-t for robust regression (custom distributional
parameter) \* change-point meta-analysis (custom auxiliary response
column) \* change-point survival (custom likelihood) \* change-point
censored regression (modifying a built-in family)

[`mcpfamily()`](https://lindeloev.github.io/mcp/dev/reference/mcpfamily.md)
is currently experimental, so its arguments may change in future
releases.

## Example: A Student-t family

We will make a Student-t family for robust regression. It has three
dpars: the location `mu`, the scale `sigma`, and the degrees of freedom
`nu`, where small `nu` gives heavy tails.

### The minimal t family

A family needs only what is required to fit the model:

``` r

student = mcpfamily(
  family = "student",  # Display name
  links = c(mu = "identity", sigma = "log", nu = "log"),  # A link function for each dpar.
  lower = c(sigma = 0, nu = 1),  # Truncation of priors for dpars not included in formulas.

  # JAGS likelihood: y ~ dt(mu, 1/sigma^2, nu). Run as_jags(fit, family = student) to see it.
  jags = list(likelihood = function(context) {
    paste0(context$y, " ~ dt(", context$dpar("mu"), ", 1 / ", context$dpar("sigma"), "^2, ", context$dpar("nu"), ")")
  })
)
```

Note on specific arguments:

- `links`: The link function of each dpar. See info-box below when it
  applies.
- `lower`: The lower bounds of `sigma` and `nu`. Priors on the constant
  `sigma_1` and `nu_1` are truncated to these bounds. See info-box below
  on when it applies
- `jags$likelihood`: Returns the JAGS code for one observation.
  `context$y` is the response variable name and `context$dpar("sigma")`
  is `sigma` on its response scale. JAGS’s
  [`dt()`](https://rdrr.io/r/stats/TDist.html) takes the precision
  1/\sigma^2, not the scale.

**When `links` and `lower` apply:** It matters whether a dpar is
explicitly included in the model formulas (e.g.,
`y ~ 1 + sigma(1) + nu(0 + x))`) or not (e.g., `y ~1`). Non-mu `links`
only apply when the dpar is included - otherwise `identity` is used,
cf. what brms does. Conversely, `lower` only applies to priors on
non-included (constant) dpars, e.g., `sigma_1`.

### Priors for custom families

Let’s define a model, simulate some data, and fit it using our `t`
family. This first attempt will fail because the minimal family has no
default priors:

``` r

# The change point model
model_t = list(
  y ~ 1,     # Plateau
  ~ 0 + x    # Joined slope
)

# Simulate some data
data_t = data.frame(x = 1:100)
data_t$y = ifelse(data_t$x < 50, 10, 10 + 0.5 * (data_t$x - 50)) + 2 * rt(100, df = 3)

# Fit it
fit = mcp(model_t, data = data_t, family = student)
```

    ## Error:
    ## ! family = student() has no default prior for `Intercept_1` and `x_2` and `nu_1` and `sigma_1`. Specify it in `prior`, e.g., `prior = list(Intercept_1 = "dnorm(0, 10)")`.

We run [`mcp()`](https://lindeloev.github.io/mcp/dev/reference/mcp.md)
with explicit priors:

``` r

prior_t = list(
  Intercept_1 = "dnorm(0, 20)",
  x_2 = "dnorm(0, 2)",
  sigma_1 = "dt(0, 5, 3)",
  nu_1 = "dgamma(2, 0.1) T(1, )"  # brms default prior
)
fit_t = mcp(model_t, data = data_t, family = student, prior = prior_t)
summary(fit_t)
```

    ## Family: student
    ## Links: mu = identity; sigma = identity; nu = identity
    ## Draws: 9000 (3 chains with iter = 3000)
    ## Segments:
    ##   1: y ~ 1
    ##   2: ~ 0 + x
    ## 
    ## Change point parameters:
    ##    parameter   mean    sd  lower  upper rhat ess_bulk ess_tail
    ##  cp_1        53.3   1.5   50.4   56.4   1.00      497     1079
    ## 
    ## Population-level parameters:
    ##    parameter   mean    sd  lower  upper rhat ess_bulk ess_tail
    ##  Intercept_1 10.10  0.35   9.43  10.80  1.00     1125     2127
    ##  x_2          0.546 0.028  0.495  0.602 1.00      566     1241
    ##  sigma_1      1.88  0.25   1.42   2.41  1.00     1757     2670
    ##  nu_1         3.7   1.5    1.9    7.5   1.00     1728     2085

Voilà, we have just fitted a t-regression with change points. We can now
verify that the priors of `sigma_1` and `nu_1` were truncated to the
bounds in `lower` via the JAGS `"T(lower, upper)"` syntax:

``` r

prior_summary(fit_t)
```

    ## # A tibble: 5 × 5
    ##   parameter   segment dpar  prior                 bounds           
    ##   <chr>         <int> <chr> <chr>                 <chr>            
    ## 1 cp_1              2 NA    dunif(1, 100)         [1, 100], ordered
    ## 2 Intercept_1       1 mu    dnorm(0, 20)          none             
    ## 3 x_2               2 mu    dnorm(0, 2)           none             
    ## 4 sigma_1           1 sigma dt(0, 5, 3) T(0, )    [0, Inf]         
    ## 5 nu_1              1 nu    dgamma(2, 0.1) T(1, ) [1, Inf]

### The complete t family

Methods that need additional R functions raise an error if they are
missing. For example,
[`fitted()`](https://lindeloev.github.io/mcp/dev/reference/execute-mcp-model.md)
needs the expected response (`r$epred`) and
[`predict()`](https://lindeloev.github.io/mcp/dev/reference/execute-mcp-model.md)
needs random draws (`r$simulate`). Let’s add these, so we have the
complete family:

``` r

student = mcpfamily(
  # Minimally required (same as above)
  family = "student",
  links = c(mu = "identity", sigma = "log", nu = "log"),
  lower = c(sigma = 0, nu = 1),  # Only applies for non-included dpars. See tip-box above.

  # JAGS code
  jags = list(likelihood = function(context) {
    paste0(context$y, " ~ dt(", context$dpar("mu"), ", 1 / ", context$dpar("sigma"), "^2, ", context$dpar("nu"), ")")
  }),

  # R functions for post-processing
  r = list(
    log_lik = function(y, dpars, data) dt((y - dpars$mu) / dpars$sigma, dpars$nu, log = TRUE) - log(dpars$sigma),
    epred = function(dpars, data, rate = FALSE) dpars$mu,
    simulate = function(n, dpars, data, rate = FALSE) dpars$mu + dpars$sigma * rt(n, dpars$nu),
    variance = function(dpars, data, rate = FALSE) ifelse(dpars$nu > 2, dpars$sigma^2 * dpars$nu / (dpars$nu - 2), Inf),

    # Only improves precision, e.g., in plot(, intervals = "predict")
    cdf = function(q, dpars, data) pt((q - dpars$mu) / dpars$sigma, dpars$nu),
    quantile = function(p, dpars, data) dpars$mu + dpars$sigma * qt(p, dpars$nu)
  ),

  # Default priors
  default_prior = tibble::tribble(
    ~dpar,   ~par_type,   ~prior,                                       ~condition,
    "mu",    "Intercept", "dnorm(mean(.y), 2.5 * sd(.y))",              "always",
    "mu",    "dummy",     "dnorm(0, 2.5 * sd(.y) / predictor_scale())", "always",
    "mu",    "slope",     "dnorm(0, 2.5 * sd(.y) / predictor_scale())", "always",
    "sigma", "Intercept", "dt(0, sd(.y), 3) T(0, )",                    "not_included",
    "sigma", "Intercept", "dt(0, 2.5, 3)",                              "included",
    "sigma", "slope",     "dt(0, 2.5 / predictor_scale(), 3)",          "always",
    "nu",    "Intercept", "dgamma(2, 0.1) T(1, )",                      "not_included"
  ),

  # AR/MA: ar() and ma() act on y before the link function (here, identity)
  garma = list(
    observed_r = function(y, data, threshold) y,
    observed_jags = function(context) context$y
  )
)
```

The prior for constant `nu` follows
[`brms`](https://paulbuerkner.com/brms/reference/set_prior.html):
`Gamma(2, 0.1)` (shape and rate), restricted to `nu > 1` so that the
expected response exists.

`garma` adds support for `ar(...)` and `ma(...)`. Its two functions are
matching response transformations in R and JAGS for the GARMA
recurrence, before applying the link function. Here, the identity.

**Tip:** The default priors for `mu` and `sigma` above are almost
identical to those for the Gaussian family. To reuse the Gaussian
defaults exactly, start with
`default_prior = as_mcpfamily(gaussian())$default_prior` and add a row
for the `nu` prior. The [meta-regression
example](#auxiliary-response-columns-a-meta-regression-example) below
reuses priors this way. The [default
priors](https://lindeloev.github.io/mcp/dev/articles/default_priors.md)
of the built-in families are good starting points when building custom
families.

You can define default priors for each combination of `dpar`,
`par_type`, and `condition`: intercepts (`"Intercept"`), coefficients of
categorical predictors (`"dummy"`), and other coefficients (`"slope"`),
as listed by `mcp_pars(fit)`. `condition` selects priors for dpars not
explicitly included (`"not_included"`) or explicitly included
(`"included"`) in any formula, e.g., `sigma_1` vs. `sigma_Intercept_1`
in `sigma(1)`. Priors use the syntax of `mcp(..., prior)`, where `.y` is
the response and `predictor_scale()` is the SD of the predictor of each
coefficient.

Now we can plot fitted curves, check predictions, and everything else:

``` r

model_t2 = list(
  y ~ 1,
  ~ 0 + x + sigma(1)  # Joined slope; change scale (models sigma with log-link)
)

# Note: no `prior` argument needed since family has default_prior now
fit_t2 = mcp(model_t2, data = data_t, family = student)

# Plot and predict
plot(fit_t2, interval = c("fitted", "predict"))
```

![](custom_families_files/figure-html/unnamed-chunk-7-1.png)

``` r

# Posterior predictive check
pp_check(fit_t2)
```

![](custom_families_files/figure-html/unnamed-chunk-7-2.png)

## Adding functionality step by step

Here is what each `family$r` function enables:

| Task | What to define | What you can do |
|----|----|----|
| Fit the model | `family`, `links`, `jags$likelihood`, `lower`, (`default_prior`) | [`summary()`](https://lindeloev.github.io/mcp/dev/reference/summary.mcpfit.md), [`plot_pars()`](https://lindeloev.github.io/mcp/dev/reference/plot_pars.md), [`hypothesis()`](https://lindeloev.github.io/mcp/dev/reference/hypothesis.md), [`fitted()`](https://lindeloev.github.io/mcp/dev/reference/execute-mcp-model.md) and [`plot_dpar()`](https://lindeloev.github.io/mcp/dev/reference/plot.mcpfit.md) for a dpar, e.g., `dpar = "sigma"`. |
| Evaluate the likelihood | `r$log_lik()` | [`log_lik()`](https://lindeloev.github.io/mcp/dev/reference/execute-mcp-model.md), [`loo()`](https://lindeloev.github.io/mcp/dev/reference/loo.mcpfit.md), [`waic()`](https://lindeloev.github.io/mcp/dev/reference/loo.mcpfit.md), JAGS-R consistency check. |
| Plot fitted curves | `r$epred()` | [`fitted()`](https://lindeloev.github.io/mcp/dev/reference/execute-mcp-model.md), [`posterior_epred()`](https://lindeloev.github.io/mcp/dev/reference/posterior_epred.mcpfit.md), [`residuals()`](https://lindeloev.github.io/mcp/dev/reference/execute-mcp-model.md), [`plot()`](https://lindeloev.github.io/mcp/dev/reference/plot.mcpfit.md). |
| Simulate responses | `r$simulate()` | [`predict()`](https://lindeloev.github.io/mcp/dev/reference/execute-mcp-model.md), [`posterior_predict()`](https://lindeloev.github.io/mcp/dev/reference/posterior_epred.mcpfit.md), [`pp_check()`](https://lindeloev.github.io/mcp/dev/reference/pp_check.md), `fit$simulate()`, [`plot(fit, interval = "predict")`](https://lindeloev.github.io/mcp/dev/reference/plot.mcpfit.md). |
| AR/MA | `garma$observed_r` and `garma$observed_jags` | `ar(...)` and `ma(...)` everywhere. |
| Predictive estimates | `r$variance()` | Less simulation noise in the predictive mean and SD from [`predict()`](https://lindeloev.github.io/mcp/dev/reference/execute-mcp-model.md). |
| Predictive intervals | `r$cdf()` and `r$quantile()`. | Less simulation noise in [`predict()`](https://lindeloev.github.io/mcp/dev/reference/execute-mcp-model.md) and [`plot(fit, interval = "predict")`](https://lindeloev.github.io/mcp/dev/reference/plot.mcpfit.md). |

## Meta-regression with change point - family with auxiliary response columns

A random-effects meta-analysis pools effect sizes y_i with known
standard errors s_i from many studies. The true effects vary between
studies with SD \tau, so y_i \sim N(\mu_i, \sqrt{\tau^2 + s_i^2}). This
is `y | se(s, sigma = TRUE)` in
[`brms`](https://paulbuerkner.com/brms/reference/addition-terms.html).
The family adds the `se()` column and the `tau` dpar, and reuses the
`mu` priors of the Student-t family:

``` r

meta = mcpfamily(
  family = "meta",
  links = c(mu = "identity", tau = "log"),
  lower = c(tau = 0),  # See tip-box for t-example

  # JAGS code, adding `tau^2` to variance
  jags = list(likelihood = function(context) {
    paste0(context$y, " ~ dnorm(", context$dpar("mu"), ", 1 / (", context$dpar("tau"), "^2 + ", context$aux("se"), "^2))")
  }),

  # R functions for post-processing, adding `tau^2` to variance
  r = list(
    log_lik = function(y, dpars, data) dnorm(y, dpars$mu, sqrt(dpars$tau^2 + data$se^2), log = TRUE),
    epred = function(dpars, data, rate = FALSE) dpars$mu,
    simulate = function(n, dpars, data, rate = FALSE) rnorm(n, dpars$mu, sqrt(dpars$tau^2 + data$se^2))
  ),

  # Set prior, copying priors from other `mcpfamily`
  default_prior = dplyr::bind_rows(
    subset(student$default_prior, dpar == "mu"),  # Copy prior
    data.frame(dpar = "tau", par_type = "Intercept", prior = "dnorm(0, sd(.y)) T(0, )", condition = "not_included")
  ),
  response = list(
    auxiliary = list(se = list(required = TRUE, operations = c("log_lik", "simulate")))
  ),
  glm_family = gaussian()
)
```

Notes on specific settings:

- **Auxiliary response columns**: Built-in families use `trials()` and
  [`weights()`](https://rdrr.io/r/stats/weights.html).
  `response$auxiliary` adds `se()`, available as `context$aux("se")` in
  JAGS and `data$se` in R. `operations` lists the R functions that need
  the column: `"epred"`, `"log_lik"`, `"simulate"`, and/or `"garma"`.
- **Copying from other mcpfamily**: Parts of other families can be
  reused, e.g., `student$default_prior` or `student$r`. To change just a
  few parts of a family, use
  [`update()`](https://rdrr.io/r/stats/update.html) as in the [censored
  regression
  example](#censored-regression-with-change-point---modifying-a-family)
  below.
- **Initial values**: `glm_family` lets `mcp` find initial change points
  by fitting the `mu` model with
  [`glm.fit()`](https://rdrr.io/r/stats/glm.html). It is not used for
  models with weights or AR/MA terms. Otherwise, initial change points
  are equally spaced.

Now let’s define a model and simulate data from it. We can ask whether
the effect size changed at some publication year:

``` r

# Change point model
model_meta = list(
  y | se(s) ~ 1,  # Plateau
  ~ 0 + year      # Joined slope
)

# Simulate with tau = 0.3
studies = data.frame(year = 1980:2025)
studies$s = runif(nrow(studies), 0.1, 1.0)
studies$y = rnorm(
  nrow(studies), 
  mean = ifelse(
    studies$year < 2005,  # cp_1 = 2005
    yes = 0.5,  # Intercept_1 = 0.5 (Plateau)
    no  = 0.5 + 0.2 * (studies$year - 2005)  # year_2 = 0.2 (joined slope)
  ),
  sd = sqrt(0.3^2 + studies$s^2)  # tau = 0.3 (heterogeneity)
)
```

Now let’s fit this meta-regression:

``` r

fit_meta = mcp(model_meta, data = studies, family = meta, par_x = "year")
summary(fit_meta)
```

    ## Family: meta
    ## Links: mu = identity; tau = identity
    ## Draws: 9000 (3 chains with iter = 3000)
    ## Segments:
    ##   1: y | se(s) ~ 1
    ##   2: ~ 0 + year
    ## 
    ## Change point parameters:
    ##    parameter     mean    sd    lower    upper rhat ess_bulk ess_tail
    ##  cp_1        2003.9   1.5   2001.2   2007.4   1.00     2682     2384
    ## 
    ## Population-level parameters:
    ##    parameter     mean    sd    lower    upper rhat ess_bulk ess_tail
    ##  Intercept_1    0.56  0.11     0.35     0.79  1.00     4365     5389
    ##  year_2         0.177 0.021    0.141    0.223 1.00     3561     3429
    ##  tau_1          0.305 0.084    0.163    0.494 1.00     3833     3603

[`plot()`](https://lindeloev.github.io/mcp/dev/reference/plot.mcpfit.md)
returns a `ggplot`, so we can scale the area of each study by its
precision 1/s_i^2, as in a forest plot:

``` r

gg = plot(fit_meta)
gg$layers[[1]]$mapping = ggplot2::aes(size = 1 / s^2)  # The first layer is the data points
gg + ggplot2::scale_size_area(max_size = 4)
```

![](custom_families_files/figure-html/unnamed-chunk-11-1.png)

Add `tau(1)` to the second segment to let the between-study
heterogeneity change too. For a fixed-effect meta-analysis, fix it to
(almost) zero: `prior = list(tau_1 = 1e-6)`.

See
[`?mcpfamily`](https://lindeloev.github.io/mcp/dev/reference/mcpfamily.md)
for more options, e.g., `response = list(is_discrete = TRUE)` for
integer-valued responses.

## Survival with change point - family with custom likelihood

**OBS:** Please think critically about the example below. I am still
learning survival analysis and used AI to generate this example
initially. I have worked through it to the best of my abilities, but the
risk of errors is higher than for other parts of this documentation. *-
Jonas Lindeløv (mcp developer)*

Consider a study that enrolls 120 patients aged 20-80 years and follows
them for up to 15 years. `age` is the age at enrollment and `eventtime`
is the number of years from enrollment until the event (e.g., death).
The clock starts at enrollment, so `age` is a fixed covariate for each
patient. Patients without an event within the 15 years are
right-censored: we only know that their event happens after 15 years.
The mean survival time is constant for patients enrolled before age 50
and then declines with age.

The mcp model is:

``` r

model_surv = list(
  eventtime | cens(censored) ~ 1,  # Plateau
  ~ 0 + age                        # Joined slope (log scale)
)
prior_surv = list(Intercept_1 = "dnorm(0, 3)", age_2 = "dnorm(0, 0.2)", shape_1 = "dgamma(2, 1)")
```

Let’s simulate the data for this model:

``` r

surv = data.frame(age = runif(120, 20, 80))
mean_time = exp(ifelse(surv$age < 50, 2.8, 2.8 - 0.06 * (surv$age - 50)))  # Intercept_1 = 2.8, age_2 = -0.06, cp_1 = 50 (log scale)
time = rweibull(120, shape = 2, scale = mean_time / gamma(1 + 1 / 2))  # shape = 2
surv$censored = as.integer(time > 15)  # 1 = right-censored, 0 = event
surv$eventtime = pmin(time, 15)  # Years until event or end of follow-up
```

Here is a Weibull family where `mu` is the mean survival time, as in
[`brms::weibull()`](https://paulbuerkner.com/brms/reference/brmsfamily.html).
An event at time t contributes the log-density \log f(t) and a censored
observation contributes the log-survival \log S(t) = -(t/s)^k, where s
is the scale and k the shape:

``` r

weibull = mcpfamily(
  family = "weibull",
  links = c(mu = "log", shape = "log"),
  lower = c(shape = 0),  # See tip-box for t-example

  # JAGS code: -log S(t) for all observations, minus log hazard for events
  jags = list(likelihood = function(context) {
    t = context$y
    k = context$dpar("shape")
    s = context$local("scale")
    c(
      paste0(s, " = ", context$dpar("mu"), " / exp(loggam(1 + 1 / ", k, "))"),
      context$zeros_trick(paste0("(", t, " / ", s, ")^", k, " - (1 - ", context$aux("cens"), ") * (log(", k, ") + (", k, " - 1) * log(", t, ") - ", k, " * log(", s, ")) + 100"))
    )
  }),

  # R functions for post-processing
  r = list(
    log_lik = function(y, dpars, data) {
      scale = dpars$mu / gamma(1 + 1 / dpars$shape)
      data$cens * pweibull(y, dpars$shape, scale, lower.tail = FALSE, log.p = TRUE) + (1 - data$cens) * dweibull(y, dpars$shape, scale, log = TRUE)
    },
    epred = function(dpars, data, rate = FALSE) dpars$mu,
    simulate = function(n, dpars, data, rate = FALSE) rweibull(n, dpars$shape, dpars$mu / gamma(1 + 1 / dpars$shape))
  ),
  response = list(
    auxiliary = list(cens = list(required = TRUE, operations = "log_lik"))
  )
)
```

Like in `brms`, `cens()` takes 1 for right-censored and 0 for observed
events. Note that the `status` column of
[`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) is the
reverse: 1 is an event.

JAGS has no censored Weibull likelihood, so we pass the negative
log-likelihood of each observation as a string to
`context$zeros_trick()`. This uses the “zeros trick”: an observed 0 from
a Poisson distribution with mean \phi has log-likelihood -\phi, so
setting \phi to the negative log-likelihood adds the log-likelihood to
the model. \phi must be non-negative, so we add a constant (100). This
multiplies the likelihood by a constant, so the posterior is unchanged.
`context$local("scale")` names a node for an intermediate value, and the
likelihood returns one string per line. The resulting JAGS code is
(`response_observed_` is 0 when sampling the prior):

``` r

scale_[i_] = mu_[i_] / exp(loggam(1 + 1 / shape_[i_]))
likelihood_phi_[i_] = response_observed_[i_] * ((eventtime[i_] / scale_[i_])^shape_[i_] - (1 - censored[i_]) * (log(shape_[i_]) + (shape_[i_] - 1) * log(eventtime[i_]) - shape_[i_] * log(scale_[i_])) + 100)
likelihood_zero_[i_] ~ dpois(likelihood_phi_[i_])
```

Because the response is now data rather than a node in JAGS, missing
responses are not supported.

`context$zeros_trick()` also applies weights, so this family supports
`eventtime | cens(censored) + weights(w)`. `mcp` applies the weights to
`r$log_lik` too. Without the zeros trick, a family supports weights only
if `jags$likelihood` uses `context$aux("weights", "1")`, which returns
`"1"` when the model has no weights. Weights raise the likelihood of
each observation to the power of its weight. This is exact for frequency
weights, e.g., one row per unique combination of `age` and `eventtime`
with a count, but not for sampling weights.

``` r

fit_surv = mcp(model_surv, data = surv, family = weibull, prior = prior_surv)
```

    ## Warning: Some parameters may not have converged well:
    ##   * rhat > 1.01 or ess_bulk < 400 or ess_tail < 400: cp_1 and Intercept_1 and age_2
    ## Inspect `summary(fit)` and `plot_pars(fit)`, and consider increasing `iter`/`warmup`, set inits manually, or simplifying the model.

``` r

summary(fit_surv)
```

    ## Family: weibull
    ## Links: mu = log; shape = identity
    ## Draws: 9000 (3 chains with iter = 3000)
    ## Segments:
    ##   1: eventtime | cens(censored) ~ 1
    ##   2: ~ 0 + age
    ## 
    ## Change point parameters:
    ##    parameter    mean     sd   lower   upper rhat ess_bulk ess_tail
    ##  cp_1        40.4    5.3    28.8    50.0    1.01      234      481
    ## 
    ## Population-level parameters:
    ##    parameter    mean     sd   lower   upper rhat ess_bulk ess_tail
    ##  Intercept_1  3.16   0.20    2.83    3.62   1.00      318      491
    ##  age_2       -0.0551 0.0079 -0.0724 -0.0411 1.01      364      681
    ##  shape_1      1.79   0.17    1.47    2.14   1.00     2052     3107
    ## 
    ## Warning: 3 parameters show poor convergence (rhat > 1.01 or ess_bulk < 400 or ess_tail < 400).

Like a Cox model, the Weibull model has proportional hazards. A
coefficient \beta on the log mean survival time corresponds to the
hazard ratio \exp(-k\beta), where k is `shape`. For example, the
simulated `age_2 = -0.06` and `shape = 2` give a hazard ratio of
\exp(0.12) \approx 1.13 per year of age after the change point, i.e.,
the hazard increases by 13% per year.

The fitted mean survival time can lie above the censored observations
(triangles) at 15, because their events happen later:

``` r

gg = plot(fit_surv, interval = "fitted")
gg$layers[[1]]$mapping = ggplot2::aes(shape = factor(censored))  # The first layer is the data points
gg
```

![](custom_families_files/figure-html/unnamed-chunk-16-1.png)

The change point is in the covariate (`age`), not in time. `r$simulate`
returns uncensored event times, so
[`predict()`](https://lindeloev.github.io/mcp/dev/reference/execute-mcp-model.md)
and
[`pp_check()`](https://lindeloev.github.io/mcp/dev/reference/pp_check.md)
show what would be observed without censoring. As in `brms`, use a
Kaplan-Meier posterior predictive check to compare these with the
censored data. `status_y` is 1 for events:

``` r

pp_check(fit_surv, type = "km_overlay", status_y = 1 - surv$censored)
```

## Censored regression with change point - modifying a family

In this example, we update an existing `mcpfamily`. Updating is simpler
than full specification and signals the similarity between the families.

Example: Measurements below a limit of detection (LOD) are often
reported as the LOD itself. E.g., if you measure the altitude of a bird
and the altimeter report altitude = 0 when the bird is below the ocean’s
surface level. A censored Gaussian (“Tobit”) model uses that the true
value is somewhere below the LOD.

Let’s simulate data where values below the LOD are censored:

``` r

bird = data.frame(time = 1:80)
latent = with(bird, ifelse(
  time < 20, 10,  # Intercept_1 = 10: Flying
  ifelse(time < 40, 10 - (time - 20),  # time_2 = -1, cp_1 = 20: Diving
  ifelse(time < 60, -10 + (time - 40),  # time_3 = 1, cp_2 = 40: Ascending
  10)))  # cp_3 = 60: Flying again
) + rnorm(80, 0, 1)  # sigma = 1
bird$underwater = as.integer(latent < 0)  # 1 = below LOD (censored)
bird$altitude = pmax(latent, 0)  # Reported altitude in meters
```

The censored Gaussian is identical to
[`gaussian()`](https://rdrr.io/r/stats/family.html), except for the
likelihood of censored observations. These contribute the probability of
being below the LOD, \log \Phi((y - \mu) / \sigma). So we take the
`mcpfamily` of [`gaussian()`](https://rdrr.io/r/stats/family.html) using
[`as_mcpfamily()`](https://lindeloev.github.io/mcp/dev/reference/as_mcpfamily.md)
and change only what differs using
[`update()`](https://rdrr.io/r/stats/update.html):

``` r

tobit = update(
  as_mcpfamily(gaussian()),
  family = "tobit",

  # JAGS code: zeros trick with the negative log-likelihood. Add 100 to keep it positive.
  jags = list(likelihood = function(context) {
    norm_args = paste0(context$y, ", ", context$dpar("mu"), ", 1 / ", context$dpar("sigma"), "^2")
    context$zeros_trick(paste0("-", context$aux("cens"), " * log(pnorm(", norm_args, ")) - (1 - ", context$aux("cens"), ") * logdensity.norm(", norm_args, ") + 100"))
  }),

  # The same log-likelihood in R
  r = list(log_lik = function(y, dpars, data) {
    data$cens * pnorm(y, dpars$mu, dpars$sigma, log.p = TRUE) + (1 - data$cens) * dnorm(y, dpars$mu, dpars$sigma, log = TRUE)
  }),
  response = list(auxiliary = list(cens = list(required = TRUE, operations = "log_lik"))),
  garma = NULL  # Remove AR/MA support
)
```

[`update()`](https://rdrr.io/r/stats/update.html) merges the elements of
`jags`, `r`, and `response` into those of
[`gaussian()`](https://rdrr.io/r/stats/family.html), so only
`jags$likelihood` and `r$log_lik` are replaced and `cens()` is added.
Everything else is inherited: links, default priors, and the remaining R
functions. These describe the uncensored values, so
[`fitted()`](https://lindeloev.github.io/mcp/dev/reference/execute-mcp-model.md)
and
[`predict()`](https://lindeloev.github.io/mcp/dev/reference/execute-mcp-model.md)
show the altitudes as if there were no LOD. We remove AR/MA support with
`garma = NULL`, because the Gaussian AR/MA recurrence uses the censored
values as if they were exact.

``` r

model_tobit = list(
  altitude | cens(underwater) ~ 1, # Plateau
  ~ 0 + time,                      # Joined slope (diving)
  ~ 0 + time,                      # Joined slope (ascending)
  ~ 0                              # Joined plateau
)
fit_tobit = mcp(model_tobit, data = bird, family = tobit)
summary(fit_tobit)
```

    ## Family: tobit
    ## Links: mu = identity; sigma = identity
    ## Draws: 9000 (3 chains with iter = 3000)
    ## Segments:
    ##   1: altitude | cens(underwater) ~ 1
    ##   2: ~ 0 + time
    ##   3: ~ 0 + time
    ##   4: ~ 0
    ## 
    ## Change point parameters:
    ##    parameter   mean    sd  lower  upper rhat ess_bulk ess_tail
    ##  cp_1        20.51  0.56  19.37  21.61  1.00     1808     2827
    ##  cp_2        40.13  0.87  38.40  41.80  1.00     2091     3368
    ##  cp_3        59.90  0.54  58.89  61.06  1.00     1789     2374
    ## 
    ## Population-level parameters:
    ##    parameter   mean    sd  lower  upper rhat ess_bulk ess_tail
    ##  Intercept_1  9.91  0.21   9.49  10.31  1.00     3616     4448
    ##  time_2      -0.995 0.085 -1.170 -0.840 1.00     1730     2990
    ##  time_3       0.985 0.080  0.834  1.151 1.00     1794     2879
    ##  sigma_1      0.952 0.091  0.795  1.155 1.00     4045     4322

The estimates are close to the simulated values. For comparison, a
Gaussian model treats the censored altitudes as exact, so it
underestimates how deep the bird dives and how fast it moves. The blue
circles are the true altitudes of the underwater observations, which the
model has not seen:

``` r

# Fit non-censored model (gaussian)
fit_gauss = mcp(list(altitude ~ 1, ~ 0 + time, ~ 0 + time, ~ 0), data = bird)

# True altitudes of the underwater observations
underwater = data.frame(time = bird$time, altitude = latent)[bird$underwater == 1, ]
gg_underwater = ggplot2::geom_point(ggplot2::aes(time, altitude), data = underwater, color = "blue", shape = 1, inherit.aes = FALSE)

# Plot
library(patchwork)
gg_tobit = plot(fit_tobit, interval = "fitted") + gg_underwater + ggplot2::labs(title = "Censored Gaussian (Tobit)")
gg_gauss = plot(fit_gauss, interval = "fitted") + gg_underwater + ggplot2::labs(title = "Gaussian")
gg_tobit / gg_gauss & ggplot2::coord_cartesian(ylim = range(latent))  # Same y-axis
```

![](custom_families_files/figure-html/unnamed-chunk-21-1.png)

## Custom JAGS code: Sampling the model directly in JAGS

If you need to customize other parts of the mcp-like model, you can run
the mcp model yourself, breaking out of the “mcp contract”.

[`as_jags()`](https://lindeloev.github.io/mcp/dev/reference/as_jags.md)
returns the JAGS code, data, and initial values of a model, e.g., to
change the JAGS code or to monitor other nodes. Here, we won’t be
changing the code, but instead just continue the meta-regression example
to demonstrate that it replicates:

``` r

jags = as_jags(fit_meta)
cbind(jags)  # List overview
```

    ##                jags       
    ## code           mcptext,1  
    ## data           list,4     
    ## inits          list,3     
    ## variable.names character,4
    ## modules        character,0
    ## levels         list,0

You can verify that the fitted values match the `summary(fit_meta)`
above:

``` r

model = rjags::jags.model(textConnection(jags$code), jags$data, jags$inits, n.chains = length(jags$inits))
draws = rjags::coda.samples(model, jags$variable.names, n.iter = 3000)
summary(draws)  # {coda} summary of draws
```

`mcp` methods cannot use draws sampled this way. Use
[`mcpfamily()`](https://lindeloev.github.io/mcp/dev/reference/mcpfamily.md)
to fit a different likelihood in `mcp`. This replaces the deprecated
`mcp(..., jags_code)`.
