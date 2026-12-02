# GDD with a synthetic control group (Ryu 2026d).

#' argmin ||target - donors w||^2 over the simplex (quadprog).
simplex_weights <- function(target, donors) {
  J <- ncol(donors)
  D <- crossprod(donors); sc <- max(abs(diag(D)), 1)
  Dm <- D / sc + diag(1e-12, J)
  dv <- as.vector(crossprod(donors, target)) / sc
  A <- cbind(rep(1, J), diag(J))
  w <- quadprog::solve.QP(Dm, dv, A, c(1, rep(0, J)), meq = 1)$solution
  w <- pmax(w, 0); w / sum(w)
}

.ar1_corr <- function(n, rho) rho^abs(outer(seq_len(n), seq_len(n), "-"))

#' One coding. treated: units; sc_donors: units of the part building the
#' synthetic control; placebo_groups: list of unit vectors (plain means).
gdd_synth <- function(df, y, unit, time, period, treated, sc_donors, placebo_groups,
                      base_period, post_period, far_periods, sign = NULL, xi = 0.05,
                      variance = c("in_sample_only", "with_in_sample", "out_of_sample", "ar1"),
                      label = "") {
  if (!is.list(placebo_groups)) placebo_groups <- list(placebo_groups)
  times <- sort(unique(df[[time]]))
  plab <- df[[period]][match(times, df[[time]])]
  tlab <- c(base_period, far_periods, post_period)
  keep <- plab %in% tlab; times <- times[keep]; tper <- match(plab[keep], tlab) - 1L
  C <- length(tlab) - 1L; R <- length(placebo_groups) + 1L
  path <- function(u) {
    sub <- df[df[[unit]] %in% u & df[[time]] %in% times, ]
    M <- tapply(sub[[y]], list(sub[[unit]], sub[[time]]), mean)
    if (anyNA(M) || nrow(M) != length(u)) stop("balanced panel required")
    M[as.character(u), as.character(times), drop = FALSE]
  }
  base <- tper == 0
  trp <- colMeans(path(treated))
  D0 <- t(path(sc_donors))                     # T x J
  tdev <- trp[base] - mean(trp[base])
  ddev <- sweep(D0[base, , drop = FALSE], 2, colMeans(D0[base, , drop = FALSE]))
  w <- simplex_weights(tdev, ddev)
  paths <- c(list(as.vector(D0 %*% w)), lapply(placebo_groups, function(u) colMeans(path(u))), list(trp))
  pm <- t(sapply(paths, function(p) sapply(0:C, function(b) mean(p[tper == b]))))
  cells <- expand.grid(b = 1:C, a = 1:R)[, c("a", "b")]
  gam <- mapply(function(a, b) (pm[a + 1, b + 1] - pm[a + 1, 1]) - (pm[1, b + 1] - pm[1, 1]), cells$a, cells$b)
  ti <- length(gam); s <- if (is.null(sign)) sign(gam[ti]) else sign
  gap <- list()
  for (a in 1:R) for (b in 0:C) {
    Dg <- paths[[a + 1]] - paths[[1]]; m <- tper == b
    gap[[paste(a, b)]] <- Dg[m] - mean(Dg[m])
  }
  w2 <- sum(w^2)
  Ng <- c(sapply(placebo_groups, length), length(treated))
  f <- 1 / Ng + w2
  out_cells <- subset(expand.grid(b = 1:C, a = 1:R), !(a == R & b == C))
  keys_out <- paste(out_cells$a, out_cells$b)
  Tt <- sapply(0:C, function(b) sum(tper == b))
  avec <- function(b) (tper == b) / Tt[b + 1] - (tper == 0) / Tt[1]
  covm <- function(sig2, Rm) {
    V <- matrix(0, ti, ti)
    for (i in 1:ti) for (j in 1:ti) {
      cgh <- if (cells$a[i] == cells$a[j]) f[cells$a[i]] else w2
      V[i, j] <- sig2 * cgh * drop(avec(cells$b[i]) %*% Rm %*% avec(cells$b[j]))
    }
    V
  }
  ka <- function(k) as.integer(strsplit(k, " ")[[1]][1])
  pooled <- function(keys) sum(sapply(keys, function(k) sum(gap[[k]]^2) / f[ka(k)])) /
    sum(sapply(keys, function(k) length(gap[[k]]) - 1))
  I <- diag(length(tper)); res_b <- c(); res_s <- c(); rho <- NA; Vs <- list()
  for (v in variance) {
    if (v == "ar1") {
      xs <- c(); ys <- c()
      for (k in keys_out) { z <- gap[[k]] / sqrt(f[ka(k)]); n <- length(z); xs <- c(xs, z[-n]); ys <- c(ys, z[-1]) }
      rho <- min(max(sum(xs * ys) / sum(xs * xs), -0.99), 0.99)
      num <- sum(sapply(keys_out, function(k) sum(gap[[k]]^2) / f[ka(k)]))
      den <- sum(sapply(keys_out, function(k) { n <- length(gap[[k]]); n - sum(.ar1_corr(n, rho)) / n }))
      sig2 <- num / den; Rm <- .ar1_corr(length(tper), rho)
    } else {
      keys <- switch(v, in_sample_only = paste(R, 0), out_of_sample = keys_out,
                     with_in_sample = c(keys_out, paste(R, 0)))
      sig2 <- pooled(keys); Rm <- I
    }
    V <- covm(sig2, Rm); Vs[[v]] <- V
    res_s[v] <- sig2; res_b[v] <- iut_lower_bound(gam, V, ti, s, xi)
  }
  list(label = label, weights = setNames(w, sc_donors), gamma = gam, MB = .ratio(gam, ti),
       sign = s, rms_gap_base = sqrt(mean(gap[[paste(R, 0)]]^2)),
       rms_gap_far = sapply(seq_len(C - 1), function(b) sqrt(mean(gap[[paste(R, b)]]^2))),
       bounds = res_b, sigma2 = res_s, rho = rho, V = Vs)
}

#' All codings; parts: named list of unit vectors. Returns results and the adverse bounds.
gdd_synth_adverse <- function(df, y, unit, time, period, treated, parts, base_period,
                              post_period, far_periods, ...) {
  res <- lapply(names(parts), function(nm)
    gdd_synth(df, y, unit, time, period, treated, parts[[nm]], unname(parts[names(parts) != nm]),
              base_period, post_period, far_periods, label = paste("SC from", nm), ...))
  names(res) <- names(parts)
  adverse <- apply(sapply(res, function(r) r$bounds), 1, min)
  list(results = res, adverse = adverse)
}
