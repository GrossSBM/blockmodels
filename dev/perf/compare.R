## Compares two runs of the harness (run.R): are the results the same, up to the precision of
## the algorithm?
##
## Usage (from the root of the package):
##   Rscript dev/perf/compare.R <reference label> <new label>
##
## For each case:
##   - em: relative difference of the objective (PL + H), largest difference of the posterior
##     probabilities, relative difference of the parameters, after one EM from the same init;
##   - estimate: largest difference of the ICL over the numbers of blocks explored, same selected
##     number of blocks, smallest ARI between the MAP clusterings at each number of blocks.
## Times: ratio new / reference (the cases are small: the gains are measured with bench.R).

args <- commandArgs(TRUE)
ref <- readRDS(file.path("dev", "perf", "results", paste0(args[1], ".rds")))
new <- readRDS(file.path("dev", "perf", "results", paste0(args[2], ".rds")))

map <- function(Z) max.col(Z, ties.method = "first")
ari <- function(a, b) {
  if (length(unique(a)) == 1 && length(unique(b)) == 1) return(1)
  tab <- table(a, b); c2 <- function(x) sum(x * (x - 1) / 2)
  s <- c2(tab); sa <- c2(rowSums(tab)); sb <- c2(colSums(tab)); e <- sa * sb / c2(sum(tab))
  (s - e) / ((sa + sb) / 2 - e)
}
ari_membership <- function(m1, m2) {
  if (is.null(m1) || is.null(m2)) return(NA)
  min(mapply(function(a, b) ari(map(a), map(b)), m1, m2))
}
num <- function(x) unlist(Filter(is.numeric, x))
rel <- function(a, b) max(abs(a - b) / pmax(abs(a), 1), na.rm = TRUE)

rows <- lapply(names(ref$results), function(name) {
  r <- ref$results[[name]]; n <- new$results[[name]]
  if (is.null(n)) return(data.frame(case = name, status = "missing"))
  err <- c(r$em$error, r$estimate$error, n$em$error, n$estimate$error)
  if (length(err)) return(data.frame(case = name, status = paste("error:", err[1])))
  J_ref <- r$em$PL + r$em$H; J_new <- n$em$PL + n$em$H
  Z_diff <- max(unlist(Map(function(a, b) max(abs(a - b)), r$em$membership, n$em$membership)))
  par_ref <- num(r$em$model); par_new <- num(n$em$model)
  Q_ref <- which.max(r$estimate$ICL); Q_new <- which.max(n$estimate$ICL)
  nQ <- min(length(r$estimate$ICL), length(n$estimate$ICL))
  icl_diff <- max(abs(r$estimate$ICL[seq_len(nQ)] - n$estimate$ICL[seq_len(nQ)]), na.rm = TRUE)
  aris <- sapply(seq_len(nQ), function(q) ari_membership(r$estimate$memberships[[q]], n$estimate$memberships[[q]]))
  data.frame(
    case = name, status = "ok",
    em_J_rel = abs(J_new - J_ref) / abs(J_ref),
    em_J_diff = J_new - J_ref,
    em_Z_max = Z_diff,
    em_par_rel = if (length(par_ref) == length(par_new)) rel(par_ref, par_new) else NA,
    quality_diff = abs(n$em$PL_quality - r$em$PL_quality),
    est_ICL_max = icl_diff,
    est_same_Q = Q_ref == Q_new && length(r$estimate$ICL) == length(n$estimate$ICL),
    est_ARI_min = min(aris, na.rm = TRUE),
    time_em = n$em$time / max(r$em$time, 1e-3),
    time_est = n$estimate$time / max(r$estimate$time, 1e-3)
  )
})
all_cols <- unique(unlist(lapply(rows, names)))
tab <- do.call(rbind, lapply(rows, function(x) { x[setdiff(all_cols, names(x))] <- NA; x[all_cols] }))
options(width = 200)
fmt <- tab
for (col in c("em_J_rel", "em_Z_max", "em_par_rel", "quality_diff")) fmt[[col]] <- formatC(tab[[col]], format = "e", digits = 1)
for (col in c("em_J_diff", "est_ICL_max", "est_ARI_min", "time_em", "time_est")) fmt[[col]] <- formatC(tab[[col]], format = "f", digits = 3)
cat(sprintf("Reference: %s (%s), new: %s (%s)\n\n", ref$label, ref$commit, new$label, new$commit))
print(fmt, row.names = FALSE)
ok <- tab$status == "ok"
cat(sprintf("\n%d cases; %d not ok; selected Q changed in %d; ICL differs by more than 1e-3 in %d; ARI < 1 in %d\n",
            nrow(tab), sum(!ok), sum(!tab$est_same_Q[ok]), sum(tab$est_ICL_max[ok] > 1e-3),
            sum(tab$est_ARI_min[ok] < 1 - 1e-12)))
cat(sprintf("Total time of the estimates: %.1f s -> %.1f s\n",
            sum(sapply(ref$results, function(r) r$estimate$time %||% 0)),
            sum(sapply(new$results, function(r) r$estimate$time %||% 0))))
