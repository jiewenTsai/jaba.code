# jaba.code

English | [繁體中文](README.zh-TW.md)

jaba.code writes a model planned by jaba as R code that you can read, change and run on its own. It also lays the algorithm out as a message graph and a table of rules. You can change them one at a time, and then write the program from the changed graph or run it directly.

Version: 0.1.1.

Status: under development. The interface may still change, the package is not on CRAN, and there is no paper describing it yet. It is meant for teaching, and for the moment when you want to know what the Gibbs sampler or the EM algorithm of a model really looks like.

## Terms

jaba.code has its own words for a few textbook things. This README uses them as follows.

| Word here | Textbook term |
|---|---|
| declaration | One statement of the model: a prior (`b ~ normal(0, 1.5, dim = J)`) or a likelihood (`y ~ bernoulli(...)`) |
| block, node | The parameters of one declared variable, updated together (all item difficulties `b`, for example). A block is one variable node of the graph |
| message graph | A factor graph: one variable node per block, one factor node per declaration, one edge for every declaration that reads a block |
| message | What the rows of one declaration contribute to the full conditional distribution of a block. For a normal message: a precision and a linear term |
| rule | What a node does with the product of its messages, which is its full conditional: `draw` (a Gibbs draw), `mode` (a conditional maximization) or `sum out` (integrate it out numerically) |
| `(augment)` | The auxiliary variables of data augmentation: Pólya–Gamma for a logit link, the latent normal response for a probit link |
| `quadrature()` variable, integrated variable | A continuous latent variable that is integrated out numerically, such as theta in IRT |
| grid, grid point | Quadrature points |
| `"em"` rules | EM for the joint posterior mode of all nodes, the person values included |
| `"ecm"` rules | ECM (expectation conditional maximization) for the posterior mode with the latent variable integrated out, as in marginal maximum likelihood with priors on the parameters |
| `"marginal"` rules | A sampler of the marginal posterior, with the latent variable integrated out (a collapsed sampler) |
| outer layer (table of related packages) | The parameters left after the latent variables are integrated out: item parameters, fixed effects, variance components |
| functional model (table of related packages) | A model given as a list of R functions (the parameters and the log joint density) |

## Installation

R 4.4 or later. Install jaba.ir, libjaba and jaba first.

```r
# install.packages("remotes")
remotes::install_github("jiewenTsai/jaba.ir")
remotes::install_github("jiewenTsai/libjaba")
remotes::install_local("jaba")           # the folder of jaba
remotes::install_local("jaba.code")      # the folder of this package
```

## Related packages

| Package | What it does |
|---|---|
| jaba.ir | The model language `jaba_model()`, the graph intermediate representation, the transforms and the declaration-level graph plan. Every other package reads it |
| jaba.rtmb | The RTMB engine: each unknown gets its own integration method (quadrature, grid, sum, Laplace); the outer layer is fitted by ML, ELGM or MCMC |
| jaba.torch | The R torch engine. Writes a model as a lumos functional model: MML, MAP, Laplace, variational inference and sampling |
| lumos | Float64 torch primitives, bijectors, quadrature and batched engines under jaba.torch |
| jaba | Conditional updates planned from the graph: Gibbs sampling and ECM, with a C++ core. jaba.code reads its models and plans |
| jaba.code | This package. Writes a jaba model's sampler or ECM as plain R code; the message graph and the rules can be edited |
| libjaba | Header-only C++ core (Polya-Gamma, truncated normal, ordinal responses, elementary symmetric functions) that jaba links to |

## Quick start

The data are a simulated 2PL (200 persons, 5 items) in long format, one row per response.

```r
library(jaba.ir)
library(jaba)
library(jaba.code)
options(width = 120)                # the tables below print on one line

set.seed(1)
N <- 200
J <- 5
theta <- rnorm(N)
a <- runif(J, 0.7, 1.5)
b <- rnorm(J)
person <- rep(seq_len(N), times = J)
item <- rep(seq_len(J), each = N)
y <- rbinom(N * J, 1, plogis(a[item] * (theta[person] - b[item])))
data <- list(y = y, person = person, item = item, N = N, J = J)

model <- jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})
cm <- cond_model(model, data)
```

### Writing the sampler

```r
code <- cond_code(cm, "gibbs")
code                                # prints the whole program
#> # Gibbs sampler written by jaba.code::cond_code() (jaba 0.10.0).
#> # One sweep: augmentation variables, then every block from its full conditional.
#> # cond_draw_pg() and cond_draw_tnorm() are the two samplers R does not have.
#> gibbs_sampler <- function(data, n_iter = 2000, n_burn = 1000, init = list()) {
#>   cond_draw_pg <- jaba::cond_draw_pg
#>   cond_draw_tnorm <- jaba::cond_draw_tnorm
#>   # sum x by group g into a vector of length n
#>   sum_by <- function(x, g, n) {
#>     s <- rowsum(x, rep_len(g, length(x)))
#>     replace(numeric(n), as.integer(rownames(s)), s[, 1])
#>   }
#>
#>   # data
#>   item <- data$item
#>   person <- data$person
#>   y <- data$y
#>
#>   # start values
#>   a <- if (is.null(init$a)) rep_len(1, 5) else init$a
#>   b <- if (is.null(init$b)) rep_len(0, 5) else init$b
#>   theta <- if (is.null(init$theta)) rep_len(0, 200) else init$theta
#>
#>   draws <- matrix(NA_real_, n_iter, 210, dimnames = list(NULL, c(sprintf("a[%d]", seq_len(5)), sprintf("b[%d]", seq_len(5)), sprintf("theta[%d]", seq_len(200)))))
#>   for (it in seq_len(n_burn + n_iter)) {
#>     # omega_y | rest ~ Polya-Gamma(size, eta), one for every row of y
#>     omega_y <- cond_draw_pg(1, a[item] * (theta[person] - b[item]))
#>
#>     # a | rest ~ N(num / prec, 1 / prec): prior N(1, 0.5), then one term per row that reads a
#>     prec <- rep_len(1 / 0.5^2, 5)
#>     num <- rep_len(1 / 0.5^2, 5)
#>     # message y -> a (logit rows)
#>     c1 <- (theta[person] - b[item])
#>     c0 <- 0
#>     prec <- prec + sum_by(omega_y * (c1 * c1), item, 5)
#>     num <- num + sum_by(c1 * ((y - 1 / 2) - omega_y * c0), item, 5)
#>     a[] <- cond_draw_tnorm(num / prec, 1 / sqrt(prec), 0, Inf)
#>
#>     # b | rest ~ N(num / prec, 1 / prec): prior N(0, 1.5), then one term per row that reads b
#>     prec <- rep_len(1 / 1.5^2, 5)
#>     num <- rep_len(0 / 1.5^2, 5)
#>     # message y -> b (logit rows)
#>     c1 <- (-a[item])
#>     c0 <- a[item] * theta[person]
#>     prec <- prec + sum_by(omega_y * (c1 * c1), item, 5)
#>     num <- num + sum_by(c1 * ((y - 1 / 2) - omega_y * c0), item, 5)
#>     b[] <- num / prec + rnorm(5) / sqrt(prec)
#>
#>     # theta | rest ~ N(num / prec, 1 / prec): prior N(0, 1), then one term per row that reads theta
#>     prec <- rep_len(1 / 1^2, 200)
#>     num <- rep_len(0 / 1^2, 200)
#>     # message y -> theta (logit rows)
#>     c1 <- a[item]
#>     c0 <- a[item] * (-b[item])
#>     prec <- prec + sum_by(omega_y * (c1 * c1), person, 200)
#>     num <- num + sum_by(c1 * ((y - 1 / 2) - omega_y * c0), person, 200)
#>     theta[] <- num / prec + rnorm(200) / sqrt(prec)
#>
#>     if (it > n_burn) draws[it - n_burn, ] <- c(a, b, theta)
#>   }
#>   list(draws = draws, values = list(a = a, b = b, theta = theta))
#> }

eval(parse(text = as.character(code)))   # defines gibbs_sampler()
set.seed(2)
fit <- gibbs_sampler(data, n_iter = 2000, n_burn = 1000)
round(colMeans(fit$draws)[1:10], 3)      # posterior means of a and b
#>   a[1]   a[2]   a[3]   a[4]   a[5]   b[1]   b[2]   b[3]   b[4]   b[5]
#>  0.753  0.711  1.219  1.241  1.278  1.050  0.577  1.611 -0.589  0.797
```

The Gibbs program borrows from jaba only the two samplers that R does not have: `cond_draw_pg()` (Pólya–Gamma) and `cond_draw_tnorm()` (truncated normal). Everything else is base R. `file =` also saves the program to a file.

The ECM program that `cond_code(cm, "ecm")` writes does not need jaba:

```r
ecm_code <- cond_code(cm, "ecm")
eval(parse(text = as.character(ecm_code)))   # defines ecm_fit()
fit_ecm <- ecm_fit(data)
round(fit_ecm$values$b, 3)                   # posterior mode of b, theta summed out on 21 nodes
#> [1]  0.915  0.502  1.467 -0.563  0.745
```

### The message graph

```r
g <- cond_messages(cm)
g
#> jaba messages: one variable node per block, one edge per declaration that reads it
#>
#> nodes
#>  node  elements update messages
#>  a       5      normal 2
#>  b       5      normal 2
#>  theta 200      normal 2
#>
#> edges (for gamma messages c1 is the row scale at 1 and c0 the row mean)
#>  from       to    kind   rows group  c1                        c0
#>  prior norm a     normal    5
#>  y (logit)  a     normal 1000 item   (theta[person] - b[item]) 0
#>  prior norm b     normal    5
#>  y (logit)  b     normal 1000 item   (-a[item])                a[item] * theta[person]
#>  prior norm theta normal  200
#>  y (logit)  theta normal 1000 person a[item]                   a[item] * (-b[item])

plot(g)                             # or cat(cond_mermaid(g)), cat(cond_dot(g))
```

Each edge is the message that one declaration sends to one node. The logit rows become normal messages through Pólya–Gamma augmentation. Their linear predictor is written as `c0 + c1 * x`, and the table lists `c1` and `c0`.

### Defining the algorithm by rules

```r
r <- cond_rules(g, "ecm")
r
#> jaba rules (ecm): what each node does with the product of its messages
#>  node      messages               act
#>  (augment) at every grid point    mean
#>  a         averaged over the grid mode
#>  b         averaged over the grid mode
#>  theta     at every grid point    sum out
#> One pass is one ECM iteration for the posterior mode with the summed-out node integrated out.

r2 <- set_rule(r, "b", "draw")      # draw the difficulties instead (a kind of stochastic EM)
r2
#> jaba rules (ecm, changed: b): what each node does with the product of its messages
#>  node      messages               act
#>  (augment) at every grid point    mean
#>  a         averaged over the grid mode
#>  b         summed over the grid   metropolis
#>  theta     at every grid point    sum out
#> A mix of draw and mode: runs like a sampler, but the draws are not a sample from the posterior.
set.seed(3)
fit_r2 <- cond_fit(r2, n_iter = 500, n_burn = 250)
names(fit_r2)
#> [1] "draws"  "accept" "values" "plan"   "eap"    "rules"  "code"
code_r2 <- cond_code(r2)            # or write these rules as a program
cat(head(code_r2, 5), sep = "\n")
#> # Sampler of the marginal posterior written by jaba.code::cond_code() (jaba 0.10.0).
#> # theta is summed out on 21 Gauss-Hermite nodes, so the density of the other nodes is the marginal posterior
#> # (the objective of the ECM algorithm). It has no closed form: every element moves by random-walk Metropolis.
#> # Some nodes draw and others take a mode or a mean: the program runs like a sampler, but its draws are not a sample
#> # from the posterior (their spread is too small). Do not read standard deviations or intervals off them.
```

The four built-in sets of rules are `"gibbs"` (every node draws), `"em"` (every node takes its mode), `"ecm"` (the integrated variable is summed out, the others take their mode) and `"marginal"` (the integrated variable is summed out, the others draw). A mix of drawing and taking modes is still written as a program, with a warning in its first lines: it runs like a sampler, but what it draws is not a sample from the posterior.

## Functions

| Task | Function | What it does |
|---|---|---|
| Write the program | `cond_code(cm, "gibbs")`, `cond_code(cm, "ecm")` | The Gibbs sampler or the ECM of one model, as one plain R function. It can be saved (`file =`), read, changed and run |
| Message graph | `cond_messages(cm)` | One node per block of parameters, one message for every declaration that reads it. It prints as two tables: nodes and edges |
| Change messages | `set_message()`, `add_message()`, `drop_message()` | Change the expressions of one message, add one, or drop one |
| Change nodes | `change_node()`, `add_node()` | Replace the update of a node, or add a node of your own |
| Rules | `cond_rules(g, "gibbs" \| "em" \| "ecm" \| "marginal")` | The algorithm as one rule per node: draw, take the mode, or sum out |
| Change rules | `set_rule()`, `set_order()` | Change what one node does, or the order within one pass |
| Graphs | `cond_mermaid()`, `cond_dot()`, `plot()` | The message graph or the rules, as Mermaid text, Graphviz DOT text or a base R plot |

A changed graph or changed rules can go to `cond_code()` to be written as a program, or to `cond_gibbs()`, `cond_ecm()` and `cond_fit()` of jaba to be run directly.

## Known limitations

- Changes to messages and nodes have an effect in jaba and jaba.code only. jaba.rtmb and jaba.torch start from the joint density of the model and have no single message to attach a change to. For the other engines to see a change, change the declarations of the model.
- `cond_code()` stops for a model it cannot write. The message starts with `jaba: cond_code() cannot write this model yet` and gives the reason. `?cond_code` lists the blocks it can write.

## Citation

There is no paper yet. `citation("jaba.code")` gives the entry for the package:

```r
citation("jaba.code")
#> To cite the jaba.code package in publications use:
#>
#>   Tsai J (2026). _jaba.code: Standalone R Code Generation and Message-Graph Rules for jaba_. R package
#>   version 0.1.1.
#>
#> A BibTeX entry for LaTeX users is
#>
#>   @Manual{,
#>     title = {{jaba.code}: Standalone R Code Generation and Message-Graph Rules for jaba},
#>     author = {Jie-Wen Tsai},
#>     year = {2026},
#>     note = {R package version 0.1.1},
#>   }
```

## License

jaba.code is free software under the GNU General Public License, version 3 or later (GPL (>= 3)); see [LICENSE.md](LICENSE.md). Copyright (C) 2026 Jie-Wen Tsai.
