# Reproduce the main numbers of Ryu (2026b, c, d) with the R package.
# Usage: Rscript reproduce.R [B]   (B = bootstrap draws, default 1999)
suppressMessages(library(gdd))
args <- commandArgs(TRUE); B <- if (length(args)) as.integer(args[1]) else 1999
r2 <- function(x) round(x, 2)
p99 <- load_prop99(); ck <- load_card_krueger(); cs <- load_castle()

cat("== 2026b Table 1: Proposition 99 ==\n")
for (y in c("packs", "log_packs")) for (bp in list(c("West", "nonWest"), c("nonWest", "West"))) {
  r <- gdd(p99, y, "region", "period", "state", bp[1], "California", "base", "post",
           bp[2], "far", sign = -1, bootstrap = B)
  cat(sprintf("%-9s base=%-7s gamma=%s  M_B=%.2f M_H=%.2f  bounds: %s\n", y, bp[1],
              paste(r2(r$gamma), collapse = "/"), r$MB, r$MH,
              paste(names(r$bounds), r2(r$bounds), sep = "=", collapse = " ")))
}
cat("\n== 2026b Table 2: Card-Krueger (384 stores; log 378) ==\n")
for (y in c("fte", "log_fte")) for (bp in list(c("PA1", "PA2"), c("PA2", "PA1"))) {
  r <- gdd(ck, y, "area", "wave", "store", bp[1], "NJ", "before", "after", bp[2],
           sign = 1, bootstrap = if (y == "fte") B else 0)
  cat(sprintf("%-7s base=%s gamma=%s se=%s M_B=%.2f M_H=%.2f bounds: %s\n", y, bp[1],
              paste(r2(r$gamma), collapse = "/"), paste(r2(sqrt(diag(r$V))), collapse = "/"), r$MB, r$MH,
              paste(names(r$bounds), r2(r$bounds), sep = "=", collapse = " ")))
}
cat("\n== 2026b castle doctrine (log homicide x 100) ==\n")
cs$y <- 100 * cs$l_homicide
for (bp in list(c("SouthNT", "OtherNT"), c("OtherNT", "SouthNT"))) {
  r <- gdd(cs, "y", "region", "period", "state", bp[1], "Treated2006", "base", "post", bp[2], "far", sign = 1)
  cat(sprintf("base=%-7s gamma=%s M_B=%.2f M_H=%.2f bounds: %s\n", bp[1], paste(r2(r$gamma), collapse = "/"),
              r$MB, r$MH, paste(names(r$bounds), r2(r$bounds), sep = "=", collapse = " ")))
}
cat("\n== 2026c Table 5 / A.1: Box-Cox profile ==\n")
ckl <- ck[!is.na(ck$log_fte), ]
specs <- list(list("P99 West", p99, "packs", "West", "nonWest", "California", "base", "post", "far", -1, 0.95, "state", "region", "period"),
              list("P99 nonWest", p99, "packs", "nonWest", "West", "California", "base", "post", "far", -1, 0.95, "state", "region", "period"),
              list("CK PA1", ckl, "fte", "PA1", "PA2", "NJ", "before", "after", c(), 1, 1.05, "store", "area", "wave"),
              list("CK PA2", ckl, "fte", "PA2", "PA1", "NJ", "before", "after", c(), 1, 1.05, "store", "area", "wave"))
for (s in specs) {
  a <- boxcox_profile(s[[2]], s[[3]], s[[13]], s[[14]], s[[12]], s[[4]], s[[6]], s[[7]], s[[8]], s[[5]], s[[9]], sign = s[[10]])
  m <- boxcox_profile(s[[2]], s[[3]], s[[13]], s[[14]], s[[12]], s[[4]], s[[6]], s[[7]], s[[8]], s[[5]], s[[9]], min_effect = s[[11]], reference = FALSE)
  t <- a$table; i <- match(c(0, 0.5, 1), round(t$lam, 1))
  cat(sprintf("%-11s M_B log/sqrt/lvl %s  L %s  smallest %.2f  min-effect %.2f  R(log/lvl) %s\n", s[[1]],
              paste(r2(t$MB[i]), collapse = "/"), paste(r2(t$MB_L[i]), collapse = "/"),
              a$claim$smallest_bound, m$claim$smallest_bound, paste(r2(t$R_ref[i[c(1, 3)]]), collapse = "/")))
}
cat("\n== 2026d Table 4: synthetic control ==\n")
parts <- list(West = sort(unique(p99$state[p99$region == "West"])),
              nonWest = sort(unique(p99$state[p99$region == "nonWest"])))
sa <- gdd_synth_adverse(p99, "packs", "state", "year", "period", "California", parts, "base", "post", "far", sign = -1)
for (nm in names(sa$results)) {
  r <- sa$results[[nm]]
  cat(sprintf("%-8s gamma=%s M_B=%.2f RMS gap base/far %.2f/%.2f rho=%.2f bounds: %s\n", nm,
              paste(r2(r$gamma), collapse = "/"), r$MB, r$rms_gap_base, r$rms_gap_far, r$rho,
              paste(names(r$bounds), r2(r$bounds), sep = "=", collapse = " ")))
}
