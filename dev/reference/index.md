# Package index

## Fit and show mcpfit

mcp() returns an `mcpfit`. These functions illuminate what this fit
contains structurally.

- [`mcp()`](https://lindeloev.github.io/mcp/dev/reference/mcp.md) : Fit
  Multiple Linear Segments and Their Change Points

- [`mcp_pars()`](https://lindeloev.github.io/mcp/dev/reference/mcp_pars.md)
  **\[experimental\]** : Model Parameters

- [`mcp_columns()`](https://lindeloev.github.io/mcp/dev/reference/mcp_columns.md)
  **\[experimental\]** : Model Data Columns

- [`prior_summary()`](https://lindeloev.github.io/mcp/dev/reference/prior_summary.md)
  **\[experimental\]** : Summarise Priors Used by an mcp Model

- [`print(`*`<mcplist>`*`)`](https://lindeloev.github.io/mcp/dev/reference/print.mcplist.md)
  : Print an mcplist

- [`print(`*`<mcptext>`*`)`](https://lindeloev.github.io/mcp/dev/reference/print.mcptext.md)
  : Nice Printing of Multiline Texts

- [`as_jags()`](https://lindeloev.github.io/mcp/dev/reference/as_jags.md)
  **\[experimental\]** : Get the JAGS Model, Data, and Initial Values of
  an mcp Model

- [`is.mcpfit()`](https://lindeloev.github.io/mcp/dev/reference/is_mcpfit.md)
  [`is_mcpfit()`](https://lindeloev.github.io/mcp/dev/reference/is_mcpfit.md)
  :

  Check if the Argument Is an `mcpfit` Object

- [`family(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/model-accessors-mcpfit.md)
  [`nobs(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/model-accessors-mcpfit.md)
  [`model.frame(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/model-accessors-mcpfit.md)
  [`formula(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/model-accessors-mcpfit.md)
  :

  Extract Model Information from an `mcpfit`

## Documentation on mcp()

Detailing the model, priors, and R objects

- [`mcp-package`](https://lindeloev.github.io/mcp/dev/reference/mcp-package.md)
  : mcp: Regression with Multiple Change Points

- [`mcp-formula`](https://lindeloev.github.io/mcp/dev/reference/mcp-formula.md)
  [`mcp_formula`](https://lindeloev.github.io/mcp/dev/reference/mcp-formula.md)
  : Model Formulas in mcp

- [`mcp-priors`](https://lindeloev.github.io/mcp/dev/reference/mcp-priors.md)
  [`mcp_priors`](https://lindeloev.github.io/mcp/dev/reference/mcp-priors.md)
  : Priors in mcp

- [`mcpfit-class`](https://lindeloev.github.io/mcp/dev/reference/mcpfit-class.md)
  [`mcpfit`](https://lindeloev.github.io/mcp/dev/reference/mcpfit-class.md)
  :

  Class `mcpfit` of Models Fitted with the mcp Package

## Visual summaries

Plotting of fits, parameters, and diagnostics.

- [`plot(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/plot.mcpfit.md)
  [`plot_dpar()`](https://lindeloev.github.io/mcp/dev/reference/plot.mcpfit.md)
  : Plot Full Fits

- [`plot_pars()`](https://lindeloev.github.io/mcp/dev/reference/plot_pars.md)
  : Plot Individual Parameters

- [`pp_check(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/pp_check.md)
  :

  Posterior Predictive Checks for `mcpfit` Objects

- [`interpolate_newdata()`](https://lindeloev.github.io/mcp/dev/reference/interpolate_newdata.md)
  **\[experimental\]** : Tibble with All Combinations of Predictors

## Textual summaries and statistics

Summaries that pertain to the whole `mcpfit` or to specific parameters.

- [`summary(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/summary.mcpfit.md)
  [`print(`*`<mcpsummary>`*`)`](https://lindeloev.github.io/mcp/dev/reference/summary.mcpfit.md)
  [`fixef(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/summary.mcpfit.md)
  [`ranef(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/summary.mcpfit.md)
  [`coef(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/summary.mcpfit.md)
  [`print(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/summary.mcpfit.md)
  :

  Summarise `mcpfit` Objects

- [`vcov(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/posterior-uncertainty-mcpfit.md)
  [`confint(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/posterior-uncertainty-mcpfit.md)
  :

  Prior and Posterior Covariance and Central Intervals for `mcpfit`
  Objects

- [`hypothesis()`](https://lindeloev.github.io/mcp/dev/reference/hypothesis.md)
  : Test Hypotheses Concerning Individual Parameters

- [`loo(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/loo.mcpfit.md)
  [`waic(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/loo.mcpfit.md)
  : Information Criteria for Model Comparison

## Extract draws or data

Per-observation summaries or draws

- [`predict(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/execute-mcp-model.md)
  [`fitted(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/execute-mcp-model.md)
  [`log_lik()`](https://lindeloev.github.io/mcp/dev/reference/execute-mcp-model.md)
  [`residuals(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/execute-mcp-model.md)
  :

  Fitted and Predicted Values of `mcpfit` Objects

- [`imputed()`](https://lindeloev.github.io/mcp/dev/reference/imputed.md)
  : Imputed Responses

- [`posterior_epred()`](https://lindeloev.github.io/mcp/dev/reference/posterior_epred.mcpfit.md)
  [`posterior_predict()`](https://lindeloev.github.io/mcp/dev/reference/posterior_epred.mcpfit.md)
  [`posterior_linpred()`](https://lindeloev.github.io/mcp/dev/reference/posterior_epred.mcpfit.md)
  :

  Posterior Prediction Draws for `mcpfit` Objects

- [`as_draws()`](https://lindeloev.github.io/mcp/dev/reference/as_draws.mcpfit.md)
  [`as_draws_df()`](https://lindeloev.github.io/mcp/dev/reference/as_draws.mcpfit.md)
  [`as_draws_array()`](https://lindeloev.github.io/mcp/dev/reference/as_draws.mcpfit.md)
  [`as_draws_matrix()`](https://lindeloev.github.io/mcp/dev/reference/as_draws.mcpfit.md)
  [`as_draws_rvars()`](https://lindeloev.github.io/mcp/dev/reference/as_draws.mcpfit.md)
  [`as.matrix(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/as_draws.mcpfit.md)
  [`as.array(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/as_draws.mcpfit.md)
  [`as.data.frame(`*`<mcpfit>`*`)`](https://lindeloev.github.io/mcp/dev/reference/as_draws.mcpfit.md)
  :

  Extract MCMC Draws from `mcpfit` Objects

- [`variables()`](https://lindeloev.github.io/mcp/dev/reference/draws-index-mcp.md)
  [`ndraws()`](https://lindeloev.github.io/mcp/dev/reference/draws-index-mcp.md)
  [`nchains()`](https://lindeloev.github.io/mcp/dev/reference/draws-index-mcp.md)
  [`niterations()`](https://lindeloev.github.io/mcp/dev/reference/draws-index-mcp.md)
  :

  Index `mcpfit` Objects

## Families

Distributional families that are not available in base R.

- [`bernoulli()`](https://lindeloev.github.io/mcp/dev/reference/bernoulli.md)
  : Bernoulli Family for mcp
- [`negbinomial()`](https://lindeloev.github.io/mcp/dev/reference/negbinomial.md)
  : Negative Binomial Family for mcp
- [`mcpfamily()`](https://lindeloev.github.io/mcp/dev/reference/mcpfamily.md)
  **\[experimental\]** : Define a Family for mcp
- [`as_mcpfamily()`](https://lindeloev.github.io/mcp/dev/reference/as_mcpfamily.md)
  **\[experimental\]** : Convert a Family to an mcpfamily
- [`update(`*`<mcpfamily>`*`)`](https://lindeloev.github.io/mcp/dev/reference/update.mcpfamily.md)
  **\[experimental\]** : Modify an mcpfamily

## Help and demos

Some showcases of typical mcp analyses. Most of these are discussed on
the [front page](https://lindeloev.github.io/mcp).

- [`mcp_example()`](https://lindeloev.github.io/mcp/dev/reference/mcp_example.md)
  [`mcp_example_data()`](https://lindeloev.github.io/mcp/dev/reference/mcp_example.md)
  : Run Example Models
- [`demo_fit`](https://lindeloev.github.io/mcp/dev/reference/demo_fit.md)
  : Pre-Fitted Example mcp Model

## Deprecated

Functions retained for backward compatibility.

- [`sd_to_prec()`](https://lindeloev.github.io/mcp/dev/reference/sd_to_prec.md)
  **\[deprecated\]** : Transform an mcp Prior to the Parameterization
  Used by JAGS
