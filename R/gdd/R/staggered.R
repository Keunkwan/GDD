# GDD for staggered adoption (Ryu 2026e).

.cohort_design <- function(Y, ug, c, T1, T0, T2, post_years = NULL) {
  yrs <- list(c - T0 + 0:(T0 - 1), c - T0 - T1 + 0:(T1 - 1),
              if (is.null(post_years)) c + 0:(T2 - 1) else post_years)
  if (!all(as.character(unlist(yrs)) %in% colnames(Y))) return(NULL)
  pm <- lapply(yrs, function(v) rowMeans(Y[, as.character(v), drop = FALSE]))
  d1 <- pm[[2]] - pm[[1]]; d2 <- pm[[3]] - pm[[1]]
  mn <- lapply(ug, function(u) c(mean(d1[u]), mean(d2[u])))
  gam <- c(mn[[2]][1] - mn[[1]][1], mn[[2]][2] - mn[[1]][2], mn[[3]][1] - mn[[1]][1], mn[[3]][2] - mn[[1]][2])
  infl <- list()
  for (k in 1:3) {
    u <- ug[[k]]; n <- length(u); sg <- if (k == 1) -1 else 1
    e1 <- (d1[u] - mn[[k]][1]) / n * sg; e2 <- (d2[u] - mn[[k]][2]) / n * sg
    for (j in seq_along(u)) {
      v <- if (k == 1) c(e1[j], e2[j], e1[j], e2[j]) else if (k == 2) c(e1[j], e2[j], 0, 0) else c(0, 0, e1[j], e2[j])
      infl[[u[j]]] <- unname(v)
    }
  }
  list(gam = gam, infl = infl)
}

.min_bound_pairs <- function(As, Bs, v, V, z) {
  best <- Inf
  for (k in seq_len(nrow(Bs))) {
    A <- As; B <- Bs[k, ]
    best <- min(best, first_failure(sum(A * v), sum(B * v), drop(A %*% V %*% A),
                                    drop(A %*% V %*% B), drop(B %*% V %*% B), z))
    if (best == 0) break
  }
  best
}

#' cohort: first treatment year (NA if never treated); control_group labels
#' never-treated units as base_label / placebo_label. weights: "equal",
#' "size", or a named numeric vector by cohort.
gdd_staggered <- function(df, y, unit, time, cohort, control_group, base_label, placebo_label,
                          T1, T0, T2, weights = "equal", sign = NULL, xi = 0.05,
                          horizons = FALSE, max_cohort_specific = 7, small_sample = TRUE) {
  Y <- tapply(df[[y]], list(as.character(df[[unit]]), df[[time]]), mean)
  info <- df[!duplicated(df[[unit]]), ]
  uid <- as.character(info[[unit]]); coh <- info[[cohort]]; nt <- is.na(coh)
  base_u <- uid[nt & info[[control_group]] == base_label]
  plac_u <- uid[nt & info[[control_group]] == placebo_label]
  cohorts <- sort(unique(coh[!nt]))
  build <- function(post_e = NULL, only = cohorts) {
    ds <- list(); used <- c(); sizes <- c()
    for (c in only) {
      tu <- uid[!nt & coh == c]
      o <- .cohort_design(Y, list(base_u, plac_u, tu), c, T1, T0, T2,
                          if (is.null(post_e)) NULL else c + post_e)
      if (is.null(o)) next
      ds[[length(ds) + 1]] <- o; used <- c(used, c); sizes <- c(sizes, length(tu))
    }
    list(ds = ds, used = used, sizes = sizes)
  }
  b0 <- build(); C <- length(b0$used)
  if (C == 0) stop("no cohort has all its window years inside the sample")
  w <- if (identical(weights, "equal")) rep(1 / C, C) else if (identical(weights, "size"))
    b0$sizes / sum(b0$sizes) else { ww <- weights[as.character(b0$used)]; ww / sum(ww) }
  z <- qnorm(1 - xi)
  analyze <- function(ds) {
    v <- unlist(lapply(ds, `[[`, "gam"))
    units <- unique(unlist(lapply(ds, function(d) names(d$infl))))
    Psi <- matrix(0, length(units), 4 * C, dimnames = list(units, NULL))
    for (k in seq_len(C)) for (u in names(ds[[k]]$infl)) Psi[u, (4 * k - 3):(4 * k)] <- ds[[k]]$infl[[u]]
    G <- length(units)
    V <- crossprod(Psi) * (if (small_sample && G > 1) G / (G - 1) else 1)
    Agg <- kronecker(t(w), diag(4))
    g <- as.vector(Agg %*% v); s <- if (is.null(sign)) sign(g[4]) else sign
    gc <- matrix(v, C, 4, byrow = TRUE)
    Pc <- apply(abs(gc[, 1:3, drop = FALSE]), 1, max); P <- max(abs(g[1:3]))
    A0 <- s * Agg[4, ]
    Bagg <- do.call(rbind, lapply(1:3, function(p) rbind(Agg[p, ], -Agg[p, ])))
    Bmax <- NULL
    for (k in 1:C) for (p in 1:3) for (a in c(-1, 1)) { B <- numeric(4 * C); B[4 * (k - 1) + p] <- -a; Bmax <- rbind(Bmax, B) }
    LC <- NA
    if (C <= max_cohort_specific) {
      ch <- expand.grid(p = 1:3, a = c(-1, 1))
      combos <- as.matrix(expand.grid(rep(list(1:6), C)))
      Bc <- t(apply(combos, 1, function(cmb) {
        B <- numeric(4 * C)
        for (k in 1:C) B[4 * (k - 1) + ch$p[cmb[k]]] <- -ch$a[cmb[k]] * w[k]
        B }))
      LC <- .min_bound_pairs(A0, Bc, v, V, z)
    }
    list(gamma = g, se = sqrt(diag(Agg %*% V %*% t(Agg))), cohort_gamma = gc, P_c = Pc,
         MB = abs(g[4]) / P, MB_C = abs(g[4]) / sum(w * Pc), MB_M = abs(g[4]) / max(Pc),
         kappa = sum(w * Pc) / P, sign = s,
         L_aggregated = .min_bound_pairs(A0, Bagg, v, V, z),
         L_cohort_specific = LC,
         L_max_cohort = .min_bound_pairs(A0, Bmax, v, V, z), V = V)
  }
  res <- analyze(b0$ds)
  res$cohorts <- b0$used; res$weights <- w; res$sizes <- b0$sizes
  if (horizons) {
    hz <- do.call(rbind, lapply(0:(T2 - 1), function(e) {
      r <- analyze(build(e, b0$used)$ds)
      data.frame(event_time = e, gamma_T = r$gamma[4], MB = r$MB, MB_C = r$MB_C, MB_M = r$MB_M,
                 L_aggregated = r$L_aggregated, L_cohort_specific = r$L_cohort_specific,
                 L_max_cohort = r$L_max_cohort)
    }))
    res$horizons <- hz
    res$L_min_over_horizons <- sapply(hz[, c("L_aggregated", "L_cohort_specific", "L_max_cohort")], min)
  }
  res
}

#' Aggregated treatment and placebo event studies.
event_study <- function(df, y, unit, time, cohort, control_group, base_label, placebo_label,
                        T1, T0, T2, weights = "equal") {
  Y <- tapply(df[[y]], list(as.character(df[[unit]]), df[[time]]), mean)
  info <- df[!duplicated(df[[unit]]), ]
  uid <- as.character(info[[unit]]); coh <- info[[cohort]]; nt <- is.na(coh)
  gu <- list(uid[nt & info[[control_group]] == base_label], uid[nt & info[[control_group]] == placebo_label])
  es <- list(); ws <- c()
  for (c in sort(unique(coh[!nt]))) {
    if (!all(as.character((c - T0 - T1):(c + T2 - 1)) %in% colnames(Y))) next
    tu <- uid[!nt & coh == c]; grp <- c(gu, list(tu))
    bs <- as.character(c - T0 + 0:(T0 - 1))
    base <- sapply(grp, function(u) mean(rowMeans(Y[u, bs, drop = FALSE])))
    e <- (-T0 - T1):(T2 - 1)
    ch <- sapply(grp, function(u) colMeans(Y[u, as.character(c + e), drop = FALSE])) - rep(base, each = length(e))
    es[[length(es) + 1]] <- cbind(ch[, 3] - ch[, 1], ch[, 2] - ch[, 1]); ws <- c(ws, length(tu))
  }
  ws <- if (identical(weights, "equal")) rep(1 / length(es), length(es)) else ws / sum(ws)
  agg <- Reduce(`+`, Map(`*`, es, ws))
  data.frame(event_time = (-T0 - T1):(T2 - 1), treated = agg[, 1], placebo = agg[, 2])
}
