# Core GDD (Ryu 2026a, 2026b): design, long and short regressions, M_B and
# M_H, and their lower confidence bounds.
#
# Cell convention: groups g = 0..R (0 base control, 1..R-1 placebo control,
# R treated); periods t = 0..C (0 base period, 1..C-1 far pre-periods,
# C post-treatment). Interactions are measured from cell (0,0); the treated
# cell is (R,C).

.design <- function(g, t, R, C, X = NULL) {
  n <- length(g)
  W <- cbind(1, sapply(seq_len(R), function(a) as.numeric(g == a)),
             sapply(seq_len(C), function(b) as.numeric(t == b)))
  if (!is.null(X)) W <- cbind(W, as.matrix(X))
  cells <- expand.grid(b = seq_len(C), a = seq_len(R))[, c("a", "b")]
  Z <- sapply(seq_len(nrow(cells)), function(k) as.numeric(g == cells$a[k] & t == cells$b[k]))
  Z <- matrix(Z, nrow = n)
  list(W = matrix(W, nrow = n), Z = Z, cells = cells)
}

#' Long regression and short-regression coefficients b = Omega gamma,
#' with CR1 cluster-robust covariances.
fit_cells <- function(y, g, t, cl, R, C, X = NULL, w = NULL) {
  d <- .design(g, t, R, C, X)
  sw <- if (is.null(w)) rep(1, length(y)) else sqrt(w)
  Xf <- cbind(d$W, d$Z)
  Xw <- Xf * sw; yw <- y * sw
  XtXi <- MASS_ginv(crossprod(Xw))
  beta <- XtXi %*% crossprod(Xw, yw)
  e <- as.vector(yw - Xw %*% beta)
  k <- ncol(d$W)
  gam <- as.vector(beta[(k + 1):ncol(Xf)])
  Ww <- d$W * sw; Zw <- d$Z * sw
  Zt <- Zw - Ww %*% qr.solve(qr(Ww), Zw)
  G <- crossprod(Zt)
  Om <- G / diag(G)
  S <- rowsum(Xw * e, cl)
  nG <- nrow(S); N <- length(y); K <- ncol(Xf)
  fac <- if (nG > 1) nG / (nG - 1) * (N - 1) / (N - K) else 1
  V <- (fac * XtXi %*% crossprod(S) %*% XtXi)[(k + 1):K, (k + 1):K, drop = FALSE]
  list(gam = gam, V = V, b = as.vector(Om %*% gam), Vb = Om %*% V %*% t(Om),
       Om = Om, cells = d$cells, n_clusters = nG)
}

MASS_ginv <- function(A, tol = sqrt(.Machine$double.eps)) {
  s <- svd(A)
  pos <- s$d > max(tol * s$d[1], 0)
  s$v[, pos, drop = FALSE] %*% (t(s$u[, pos, drop = FALSE]) / s$d[pos])
}

.ratio <- function(v, ti) {
  P <- max(abs(v[-ti]))
  if (P == 0) return(if (v[ti] != 0) Inf else NaN)
  abs(v[ti]) / P
}

.inequalities <- function(n, ti, s) {
  out <- list()
  for (p in setdiff(seq_len(n), ti)) for (a in c(-1, 1)) {
    A <- numeric(n); A[ti] <- s
    B <- numeric(n); B[p] <- a
    out[[length(out) + 1]] <- list(A = A, B = B, p = p, a = a)
  }
  out
}

#' Smallest M >= 0 at which (a + bM)/sqrt(p + 2qM + rM^2) < z (exact).
first_failure <- function(a, b, p, q, r, z) {
  if (a - z * sqrt(max(p, 0)) <= 0) return(0)
  A2 <- b * b - z * z * r; B2 <- 2 * (a * b - z * z * q); C2 <- a * a - z * z * p
  roots <- numeric(0)
  if (abs(A2) < 1e-14) {
    if (abs(B2) > 1e-14) roots <- -C2 / B2
  } else {
    disc <- B2 * B2 - 4 * A2 * C2
    if (disc >= 0) roots <- c((-B2 - sqrt(disc)) / (2 * A2), (-B2 + sqrt(disc)) / (2 * A2))
  }
  cand <- sort(roots[roots > 0 & a + b * roots >= -1e-12])
  for (m in cand) {
    eps <- 1e-9 * max(1, m)
    vm <- p + 2 * q * (m + eps) + r * (m + eps)^2
    if (a + b * (m + eps) - z * sqrt(max(vm, 0)) < 0) return(m)
  }
  Inf
}

#' Normal lower confidence bound (intersection-union of one-sided tests).
iut_lower_bound <- function(v, V, ti, sign = NULL, xi = 0.05) {
  s <- if (is.null(sign)) sign(v[ti]) else sign
  if (s == 0) return(0)
  z <- qnorm(1 - xi)
  min(sapply(.inequalities(length(v), ti, s), function(q)
    first_failure(sum(q$A * v), sum(q$B * v), drop(q$A %*% V %*% q$A),
                  drop(q$A %*% V %*% q$B), drop(q$B %*% V %*% q$B), z)))
}

.grid_first_failure <- function(f, crit, Mmax = 200) {
  grid <- c(seq(0, 10, length.out = 501), seq(10, Mmax, length.out = 191)[-1])
  bad <- which(f(grid) <= crit(grid))
  if (!length(bad)) return(Inf)
  i <- bad[1]; if (i == 1) return(0)
  lo <- grid[i - 1]; hi <- grid[i]
  for (k in 1:40) { mid <- (lo + hi) / 2; if (f(mid) <= crit(mid)) hi <- mid else lo <- mid }
  (lo + hi) / 2
}

.quant_cols <- function(M, prob) apply(M, 2, quantile, probs = prob, names = FALSE, type = 7)

.boot_t_bound <- function(v, V, dv, dV, ti, s, xi) {
  best <- Inf
  for (q in .inequalities(length(v), ti, s)) {
    A <- q$A; B <- q$B; a <- sum(A * v); b <- sum(B * v)
    va <- dv %*% A; vb <- dv %*% B
    pa <- sapply(dV, function(S) drop(A %*% S %*% A))
    pq <- sapply(dV, function(S) drop(A %*% S %*% B))
    pr <- sapply(dV, function(S) drop(B %*% S %*% B))
    p0 <- drop(A %*% V %*% A); q0 <- drop(A %*% V %*% B); r0 <- drop(B %*% V %*% B)
    f <- function(M) (a + b * M) / sqrt(p0 + 2 * q0 * M + r0 * M^2)
    crit <- function(M) {
      cs <- outer(as.vector(va), rep(1, length(M))) + outer(as.vector(vb), M)
      ch <- a + b * M
      se <- sqrt(pmax(outer(pa, rep(1, length(M))) + 2 * outer(pq, M) + outer(pr, M^2), 1e-300))
      .quant_cols(sweep(cs, 2, ch) / se, 1 - xi)
    }
    best <- min(best, .grid_first_failure(f, crit))
  }
  best
}

.percentile_bound <- function(v, dv, ti, s, xi) {
  err <- sweep(dv, 2, v)
  best <- Inf
  for (q in .inequalities(length(v), ti, s)) {
    a <- sum(q$A * v); b <- sum(q$B * v)
    ea <- as.vector(err %*% q$A); eb <- as.vector(err %*% q$B)
    f <- function(M) a + b * M
    crit <- function(M) .quant_cols(outer(ea, rep(1, length(M))) + outer(eb, M), 1 - xi)
    best <- min(best, .grid_first_failure(f, crit))
  }
  best
}

.cluster_bootstrap <- function(y, g, t, cl, R, C, X, w, B) {
  u <- unique(cl)
  idx <- split(seq_along(cl), factor(cl, levels = u))
  gu <- sapply(idx, function(i) g[i[1]])
  strata <- split(u, gu)
  dv <- matrix(NA, B, R * C); dV <- vector("list", B); db <- dv; dVb <- dV
  for (k in seq_len(B)) {
    pick <- unlist(lapply(strata, function(cs) cs[sample.int(length(cs), length(cs), replace = TRUE)]))
    rows <- unlist(idx[as.character(pick)], use.names = FALSE)
    newcl <- rep(seq_along(pick), times = lengths(idx[as.character(pick)]))
    o <- fit_cells(y[rows], g[rows], t[rows], newcl, R, C,
                   if (is.null(X)) NULL else as.matrix(X)[rows, , drop = FALSE],
                   if (is.null(w)) NULL else w[rows])
    dv[k, ] <- o$gam; dV[[k]] <- o$V; db[k, ] <- o$b; dVb[[k]] <- o$Vb
  }
  list(v = dv, V = dV, b = db, Vb = dVb)
}

.conley_taber <- function(y, g, t, cl, R, C, B, w = NULL) {
  if (is.null(w)) w <- rep(1, length(y))
  key <- paste(cl, t, sep = "\r")
  sy <- tapply(y * w, key, sum); sw <- tapply(w, key, sum)
  ucl <- unique(cl)
  W <- matrix(NA, length(ucl), C + 1)
  for (b in 0:C) W[, b + 1] <- (sy / sw)[paste(ucl, b, sep = "\r")]
  if (anyNA(W)) stop("every cluster must be observed in every period")
  grp <- g[match(ucl, cl)]
  contr <- function(gm) {  # gm: list of (B x (C+1)) matrices by group 0..R
    out <- NULL
    for (a in 1:R) for (b in 1:C)
      out <- cbind(out, (gm[[a + 1]][, b + 1] - gm[[a + 1]][, 1]) - (gm[[1]][, b + 1] - gm[[1]][, 1]))
    out
  }
  gm0 <- lapply(0:R, function(a) matrix(colMeans(W[grp == a, , drop = FALSE]), 1))
  v0 <- as.vector(contr(gm0))
  dev <- NULL
  for (a in 0:(R - 1)) {
    Wa <- W[grp == a, , drop = FALSE]; Gh <- nrow(Wa)
    dev <- rbind(dev, sweep(Wa, 2, colMeans(Wa)) * (if (Gh > 1) sqrt(Gh / (Gh - 1)) else 0))
  }
  dchg <- dev - dev[, 1]
  gm <- vector("list", R + 1)
  for (a in 0:(R - 1)) {
    Wa <- W[grp == a, , drop = FALSE]; n <- nrow(Wa)
    gm[[a + 1]] <- t(sapply(seq_len(B), function(k) colMeans(Wa[sample.int(n, n, TRUE), , drop = FALSE])))
  }
  Wt <- W[grp == R, , drop = FALSE]; nt <- nrow(Wt)
  gm[[R + 1]] <- t(sapply(seq_len(B), function(k)
    colMeans(Wt + dchg[sample.int(nrow(dchg), nt, TRUE), , drop = FALSE])))
  list(v0 = v0, draws = contr(gm))
}

.make_cells <- function(df, group, period, base_group, treated_group, base_period,
                        post_period, placebo_groups = c(), far_periods = c()) {
  glab <- c(base_group, placebo_groups, treated_group)
  tlab <- c(base_period, far_periods, post_period)
  d <- df[df[[group]] %in% glab & df[[period]] %in% tlab, , drop = FALSE]
  d$.g <- match(d[[group]], glab) - 1L
  d$.t <- match(d[[period]], tlab) - 1L
  list(d = d, R = length(glab) - 1L, C = length(tlab) - 1L)
}

#' Estimate a GDD design and its lower confidence bounds.
#'
#' @param df long data frame; y, group, period, cluster are column names.
#' @param sign claimed sign (+1/-1), fixed in advance.
#' @param bootstrap number of stratified cluster bootstrap-t draws (0 = skip).
#' @param conley_taber number of Conley-Taber-type draws (0 = skip);
#'   conley_taber_sets repeats them and reports the median.
gdd <- function(df, y, group, period, cluster, base_group, treated_group,
                base_period, post_period, placebo_groups = c(), far_periods = c(),
                sign = NULL, xi = 0.05, covariates = NULL, weights = NULL,
                bootstrap = 0, conley_taber = 0, conley_taber_sets = 1,
                seed = 1, label = "") {
  mc <- .make_cells(df, group, period, base_group, treated_group, base_period,
                    post_period, placebo_groups, far_periods)
  d <- mc$d; R <- mc$R; C <- mc$C
  d <- d[!is.na(d[[y]]), , drop = FALSE]
  yy <- as.numeric(d[[y]]); g <- d$.g; t <- d$.t; cl <- d[[cluster]]
  X <- if (length(covariates)) as.matrix(d[, covariates, drop = FALSE]) else NULL
  w <- if (is.null(weights)) NULL else d[[weights]]
  o <- fit_cells(yy, g, t, cl, R, C, X, w)
  ti <- length(o$gam)
  s <- if (is.null(sign)) sign(o$gam[ti]) else sign
  bounds <- c(MB_L_normal = iut_lower_bound(o$gam, o$V, ti, s, xi),
              MH_L_normal = iut_lower_bound(o$b, o$Vb, ti, s, xi))
  set.seed(seed)
  if (bootstrap > 0) {
    bs <- .cluster_bootstrap(yy, g, t, cl, R, C, X, w, bootstrap)
    bounds["MB_L_bootstrap"] <- .boot_t_bound(o$gam, o$V, bs$v, bs$V, ti, s, xi)
    bounds["MH_L_bootstrap"] <- .boot_t_bound(o$b, o$Vb, bs$b, bs$Vb, ti, s, xi)
  }
  if (conley_taber > 0) {
    if (!is.null(X)) stop("Conley-Taber-type bound is implemented without covariates")
    vals <- replicate(conley_taber_sets, {
      ct <- .conley_taber(yy, g, t, cl, R, C, conley_taber, w)
      .percentile_bound(ct$v0, ct$draws, ti, s, xi)
    })
    bounds["MB_L_conley_taber"] <- median(vals)
  }
  kind <- ifelse(o$cells$a == R & o$cells$b == C, "treatment",
          ifelse(o$cells$a == R, "time placebo",
          ifelse(o$cells$b == C, "group placebo", "corner placebo")))
  tab <- data.frame(cell = sprintf("(%d,%d)", o$cells$a, o$cells$b), kind = kind,
                    gamma = o$gam, se_gamma = sqrt(diag(o$V)),
                    b_short = o$b, se_b = sqrt(diag(o$Vb)))
  structure(list(table = tab, gamma = o$gam, V = o$V, b = o$b, Vb = o$Vb,
                 MB = .ratio(o$gam, ti), MH = .ratio(o$b, ti), sign = s,
                 bounds = bounds, n_clusters = o$n_clusters, label = label),
            class = "gdd_result")
}

print.gdd_result <- function(x, digits = 4, ...) {
  cat("GDD result", x$label, "\n")
  print(x$table, digits = digits, row.names = FALSE)
  cat(sprintf("M_B = %.3f   M_H = %.3f   claimed sign = %+d\n", x$MB, x$MH, as.integer(x$sign)))
  for (k in names(x$bounds)) cat(sprintf("  %-18s %.3f\n", k, x$bounds[[k]]))
  invisible(x)
}

#' Adverse reading over codings: list of argument lists overriding labels.
gdd_adverse <- function(df, codings, ...) {
  res <- lapply(codings, function(cd) do.call(gdd, c(list(df = df), modifyList(list(...), cd))))
  keys <- unique(unlist(lapply(res, function(r) names(r$bounds))))
  adverse <- sapply(keys, function(k) min(sapply(res, function(r) r$bounds[[k]])))
  list(results = res, adverse = adverse)
}
