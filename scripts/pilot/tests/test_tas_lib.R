# Synthetic tests with known answers for scripts/pilot/tas_lib.R. Base R + stopifnot, < 60 s.
# Run (repo root): ~/micromamba/envs/gbm-asgr2-pipeline/bin/Rscript scripts/pilot/tests/test_tas_lib.R
suppressPackageStartupMessages(library(edgeR))
source("scripts/pilot/tas_lib.R")
ok <- function(name) cat(sprintf("PASS  %s\n", name))
set.seed(1)

# (1) with_seed restores the caller's RNG stream
set.seed(7); a <- runif(1); set.seed(7); invisible(with_seed(42, function() runif(5))); b <- runif(1)
stopifnot(identical(a, b))
ok("(1) with_seed restores RNG state")

# (2) matching: k x n_pos distinct negatives, depth balanced although negatives are shallower on average
dp <- exp(rnorm(50, 8.5, 0.3)); dn <- exp(rnorm(2000, 8, 0.5))
m <- match_negatives(dp, dn, k = 3)
stopifnot(length(m) == 150, !anyDuplicated(m), abs(median(log10(dp)) - median(log10(dn[m]))) < 0.03,
          identical(m, match_negatives(dp, dn, k = 3)))
stopifnot(identical(match_negatives(dp[1:10], dn[1:20], k = 3), 1:20))
ok("(2) match_negatives: size, no reuse, depth balance, deterministic, all-negatives fallback")

# (3) glm_logor: depth-only gene with deeper group-1 cells -> logOR ~ 0; true effect recovered
n <- 4000; g <- rep(0:1, each = n / 2); umi <- exp(rnorm(n, 8 + 0.5 * g, 0.4))
y0 <- runif(n) < plogis(-12 + 1.2 * log(umi))
r0 <- glm_logor(y0, g, data.frame(lu = log(umi)))
y1 <- runif(n) < plogis(-12 + 1.2 * log(umi) + 1 * g)
r1 <- glm_logor(y1, g, data.frame(lu = log(umi)))
stopifnot(abs(r0["logor"]) < 2.5 * r0["se"], abs(r1["logor"] - 1) < 3 * r1["se"], is.na(glm_logor(rep(TRUE, 10), 1:10)["logor"]))
ok("(3) glm_logor: depth confound removed, effect recovered, separation -> NA")

# (4) dl_meta: homogeneous -> tau2 0 and est = weighted mean; heterogeneous -> tau2 > 0; k = 1 passes through
h <- dl_meta(c(1, 1, 1), c(0.1, 0.2, 0.3))
stopifnot(abs(h["est"] - 1) < 1e-9, h["tau2"] == 0, h["k"] == 3)
het <- dl_meta(c(-2, 0, 2, 4), rep(0.1, 4))
stopifnot(het["tau2"] > 1, abs(het["est"] - 1) < 1e-9)
one <- dl_meta(c(0.5, NA), c(0.2, 0.1))
stopifnot(one["k"] == 1, abs(one["est"] - 0.5) < 1e-9)
ok("(4) dl_meta: fixed/random weights, NA handling")

# (5) tier_rule
stopifnot(tier_rule(11, 0.01, 1, c(0.5, 0.8), c(7, 4)) == "CONFIRMATORY",
          tier_rule(4, 0.01, 1, c(0.5, 0.8), c(2, 2)) == "EXPLORATORY",
          tier_rule(11, 0.2, 1, c(0.5, 0.8), c(7, 4)) == "EXPLORATORY",
          tier_rule(11, 0.01, 1, c(0.5, -0.8), c(7, 4)) == "EXPLORATORY",
          tier_rule(11, 0.01, 1, c(0.5, 0.8), c(10, 1)) == "EXPLORATORY",
          tier_rule(11, 0.01, 1, c(0.5, NA), c(7, 4)) == "EXPLORATORY")
# three cohorts: direction judged on cohorts with >= 2 patients, at least two of them
stopifnot(tier_rule(11, 0.01, 1, c(0.5, 0.8, NA), c(7, 4, 1)) == "CONFIRMATORY",
          tier_rule(11, 0.01, 1, c(0.5, 0.8, -0.2), c(7, 4, 3)) == "EXPLORATORY",
          tier_rule(11, 0.01, 1, c(0.5, NA, NA), c(7, 1, 0)) == "EXPLORATORY")
# dc_threshold: per-patient 10th percentile of cDC2; < 20 cDC2 cells -> cohort-pooled percentile
th <- dc_threshold(c(1:20, 101:105, 7, 7), c(rep("cDC2", 25), "Mono", "BDM"), c(rep("a", 20), rep("b", 5), "a", "b"))
stopifnot(abs(th[["a"]] - quantile(1:20, 0.1)) < 1e-9, abs(th[["b"]] - quantile(c(1:20, 101:105), 0.1)) < 1e-9)
ok("(5) tier_rule: all three conditions required")

# (6) fit_pseudobulk: 6 patients, gene UP 2x in positives, NULL genes flat
ng <- 500; np <- 6
mu <- exp(rnorm(ng, 4, 1)); pat <- rep(sprintf("P%d", 1:np), each = 2); st <- rep(c("neg", "pos"), np)
pe <- rep(exp(rnorm(np, 0, 0.3)), each = 2)
Y <- sapply(seq_along(st), function(j) rnbinom(ng, mu = mu * pe[j] * ifelse(st[j] == "pos" & seq_len(ng) <= 5, 2, 1), size = 20))
rownames(Y) <- sprintf("G%03d", 1:ng)
r <- fit_pseudobulk(Y, pat, st)
up <- r[r$feature %in% sprintf("G%03d", 1:5), ]
stopifnot(all(up$logFC > 0.6), mean(up$FDR < 0.05) >= 0.8, mean(r$FDR[!r$feature %in% up$feature] < 0.05) < 0.02)
rc <- fit_pseudobulk(Y[, 1:4], pat[1:4], st[1:4], keep = r$feature)
stopifnot(nrow(rc) >= nrow(r) - 5, all(sign(rc$logFC[rc$feature %in% up$feature]) == 1))
ok("(6) fit_pseudobulk: true up genes found, nulls controlled, cohort fit on given gene set")

# (7) set_score: mean log1p CP10k over present genes; absent set -> NA
cnt <- matrix(c(0, 10, 5, 5), 2, dimnames = list(c("A", "B"), c("c1", "c2")))
s <- set_score(cnt, c("A", "B", "Z"), c(10, 10))
stopifnot(abs(s[1] - mean(log1p(c(0, 1e4)))) < 1e-9, all(is.na(set_score(cnt, "Z", c(10, 10)))))
ok("(7) set_score")
cat("all tests passed\n")
