# Box-Cox profile, claim rule, minimum proportional effect, reference
# multiple (Ryu 2026c).

.boxcox <- function(y, lam) {
  if (any(y <= 0)) stop("Box-Cox needs a positive outcome")
  if (abs(lam) < 1e-12) log(y) else (y^lam - 1) / lam
}
.boxcox_inv <- function(x, lam) if (abs(lam) < 1e-12) exp(x) else (1 + lam * x)^(1 / lam)

#' R(lambda) = max over lambda0 != lambda of kappa * m.
reference_multiple <- function(y, g, t, R, C, lam, candidates = seq(0, 1, by = 0.1)) {
  best <- -Inf; det <- NULL
  for (l0 in candidates) {
    if (abs(l0 - lam) < 1e-9) next
    z <- .boxcox(y, l0)
    mu <- outer(0:R, 0:C, Vectorize(function(a, b) mean(z[g == a & t == b])))
    mu[R + 1, C + 1] <- mu[R + 1, 1] + mu[1, C + 1] - mu[1, 1]
    da <- mu[, 1] - mu[1, 1]; db <- mu[1, ] - mu[1, 1]
    A <- abs(outer(da[-1], db[-1]))
    tr <- A[R, C]; A[R, C] <- NA
    m <- if (max(A, na.rm = TRUE) > 0) tr / max(A, na.rm = TRUE) else Inf
    L <- .boxcox_inv(mu, l0)
    kap <- (max(L) / min(L))^abs(lam - 2 * l0)
    if (kap * m > best) { best <- kap * m; det <- c(lambda0 = l0, kappa = kap, m = m) }
  }
  list(R = best, detail = det)
}

#' M_B and its normal lower bound at each lambda; the claim rule takes the
#' smallest bound. min_effect = d divides the treated post outcomes by d
#' (d = 0.95: a fall of at least 5 percent; sign follows d).
boxcox_profile <- function(df, y, group, period, cluster, base_group, treated_group,
                           base_period, post_period, placebo_groups = c(), far_periods = c(),
                           sign = NULL, lambdas = seq(0, 1, by = 0.1), min_effect = NULL,
                           xi = 0.05, reference = TRUE) {
  mc <- .make_cells(df, group, period, base_group, treated_group, base_period,
                    post_period, placebo_groups, far_periods)
  d <- mc$d[!is.na(mc$d[[y]]), ]; R <- mc$R; C <- mc$C
  yy <- as.numeric(d[[y]]); g <- d$.g; t <- d$.t; cl <- d[[cluster]]
  s <- sign
  if (!is.null(min_effect)) {
    tr <- g == R & t == C
    yy[tr] <- yy[tr] / min_effect
    s <- if (min_effect > 1) 1 else -1
  }
  rows <- lapply(lambdas, function(lam) {
    o <- fit_cells(.boxcox(yy, lam), g, t, cl, R, C)
    ti <- length(o$gam); ss <- if (is.null(s)) sign(o$gam[ti]) else s
    r <- data.frame(lam = lam, right_sign = sign(o$gam[ti]) == ss, gamma_T = o$gam[ti],
                    se_T = sqrt(o$V[ti, ti]), MB = .ratio(o$gam, ti),
                    MB_L = iut_lower_bound(o$gam, o$V, ti, ss, xi))
    if (reference && is.null(min_effect)) r$R_ref <- reference_multiple(yy, g, t, R, C, lam, lambdas)$R
    r
  })
  tab <- do.call(rbind, rows)
  k <- which.min(tab$MB_L)
  list(table = tab, claim = list(smallest_bound = tab$MB_L[k], at_lambda = tab$lam[k],
                                 sign = s, min_effect = min_effect))
}
