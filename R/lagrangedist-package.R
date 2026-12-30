#' lagrangedist: Lagrangian and Quasi-Probability Discrete Distributions
#'
#' Density, distribution, quantile and random generation functions for count
#' and bounded count distributions described by Consul and Famoye (2006).
#'
#' @details
#' ## Distribution families
#' \tabular{lll}{
#'   **Functions** \tab **Distribution** \tab **Support** \cr
#'   [dlkd()] \tab Lagrangian Katz, also truncated and normalized \tab
#'     counts, or finite \cr
#'   [dzilkd()] \tab Zero-inflated Lagrangian Katz \tab counts, or finite \cr
#'   [dqbd2()] \tab Quasi-binomial of type II \tab 0 to `size` \cr
#'   [dqpd2()] \tab Quasi-Polya of type II \tab 0 to `size`
#' }
#' Each family has the usual four functions, with prefixes `d`, `p`, `q` and
#' `r`.
#'
#' ## C++ header interface
#' The computations are implemented in headers installed with the package,
#' which other packages can use through `LinkingTo: Rcpp, RcppArmadillo,
#' lagrangedist` in `DESCRIPTION` and `#include <lagrangedist.h>` in the C++
#' sources. The package also needs `Imports: Rcpp` with `importFrom(Rcpp, sourceCpp)`
#' in `NAMESPACE`, `SystemRequirements: C++17`, and the libraries used by the
#' headers, with the line `PKG_LIBS = $(LAPACK_LIBS) $(BLAS_LIBS) $(FLIBS)` in
#' `src/Makevars` and `src/Makevars.win`.
#' The interface consists of scalar functions in two namespaces:
#' \tabular{lll}{
#'   **Namespace** \tab **Name** \tab **Content** \cr
#'   `lkd` \tab `logpmf_orth` \tab log mass \cr
#'   `lkd` \tab `logpmf_mubbeta` \tab log mass \cr
#'   `lkd` \tab `derivs_orth` \tab derivatives \cr
#'   `lkd` \tab `derivs_orth_real` \tab derivatives, real counts \cr
#'   `lkd` \tab `eval_trunc_orth` \tab truncated form \cr
#'   `lkd` \tab `xmax_support_orth` \tab last count \cr
#'   `lkd` \tab `xmax_support` \tab last count, rounded \cr
#'   `lkd` \tab `lkd_cdf_scalar` \tab distribution \cr
#'   `lkd` \tab `lkd_quantile_scalar` \tab quantile \cr
#'   `lkd` \tab `rlkd_inversion` \tab sampling \cr
#'   `lkd` \tab `rlkd_branching` \tab sampling \cr
#'   `lkd` \tab `rlkd_auto` \tab sampling \cr
#'   `lkd` \tab `zilkd_logpmf_scalar` \tab zero-inflated log mass \cr
#'   `lkd` \tab `zilkd_cdf_scalar` \tab zero-inflated distribution \cr
#'   `lkd` \tab `zilkd_quantile_scalar` \tab zero-inflated quantile \cr
#'   `qpd2` \tab `check_qpd2_full_domain` \tab parameter check \cr
#'   `qpd2` \tab `qpd2_logpmf_scalar` \tab log mass \cr
#'   `qpd2` \tab `qpd2_deriv_scalar` \tab derivatives \cr
#'   `qpd2` \tab `qpd2_canonical_fisher_scalar` \tab information \cr
#'   `qpd2` \tab `qpd2_cdf_scalar` \tab distribution \cr
#'   `qpd2` \tab `qpd2_quantile_scalar` \tab quantile \cr
#'   `qpd2` \tab `qpd2_rng_inversion_u` \tab sampling \cr
#'   `qpd2` \tab `AliasTable` \tab sampling
#' }
#' Both namespaces are inside `lagrangedist`. Derivatives from the functions
#' `derivs_orth`, `derivs_orth_real` and `eval_trunc_orth` are taken with respect to
#' \eqn{(\mu, \phi, \beta)}{(mu, phi, beta)}; those of `qpd2_deriv_scalar` and
#' the expected information matrix are with respect to
#' \eqn{(p, s, r)}{(p, s, r)}. `eval_trunc_orth` also gives the normalizing
#' constant and the moments, and the sampling functions of `lkd` take a
#' user-supplied generator.
#' `xmax_support_orth` and `xmax_support` take \eqn{(\mu, \phi, \beta)}{(mu, phi, beta)}
#' and \eqn{(a, b, \beta)}{(a, b, beta)} and return an `int`: -1 for a law that is not
#' truncated, and at most `lkd::kMaxCount`, which stands for every larger count. An
#' end that cannot be formed in double precision is replaced by an integer lower
#' bound of it, for which `lkd_support_end()` gives `NaN`; `xmax_support` then
#' returns 1.
#' The argument `order` of the derivative functions selects the value only
#' (0), the gradient (1) or the gradient and Hessian (2).
#' `derivs_orth_real` takes the count as a `double`: any non-negative integer, or a
#' real number of at least 10, where the log mass is continued through the gamma
#' function, as needed by quadrature rules over long supports.
#'
#' The derivatives of `eval_trunc_orth` are sums over the support. For 4,427
#' parameter sets with \eqn{\phi/\phi_{\min}}{phi/phi_min} from 1e-20 to 1 and
#' supports of up to 1,100 counts, the largest error of a derivative was 4e-12 times
#' the larger of one and its absolute value. After 65,536 counts the rest of a support
#' is added in blocks with an error bound. With
#' \eqn{\beta}{beta} between -1e9 and -1e4 or \eqn{1 - \beta}{1 - beta} between 1e-9 and
#' 1e-4, the largest error measured was 2e-13 and an evaluation took at most 0.05 seconds. The
#' result is not valid when the counts that contribute to the sums exceed about 9e15, as
#' for \eqn{\phi}{phi} next to \eqn{\phi_{\min}}{phi_min} at \eqn{\beta}{beta} near
#' -1e14. It is also not valid when counts above `.Machine$integer.max` contribute and
#' cannot be added in blocks, as at \eqn{\beta = 0}{beta = 0} or where more than
#' 131,072 blocks or single counts would be needed.
#' `qpd2_deriv_scalar` requires
#' at least one trial. A derivative above the largest double, such as a second derivative
#' for \eqn{p}{p} near 1e-160, is infinite with its sign, and `valid` is still `true`: the
#' value and the other derivatives can be used, so a caller that needs finite derivatives
#' has to check them. `qpd2_canonical_fisher_scalar` returns a matrix of `NaN` if the
#' gradient at some count is infinite, as for \eqn{p}{p} near 1e-310.
#'
#' @references
#' Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability Distributions*.
#' \enc{Birkhäuser}{Birkhauser}, Boston. \doi{10.1007/0-8176-4477-6}
#'
#' @keywords internal
"_PACKAGE"

#' @useDynLib lagrangedist, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL
