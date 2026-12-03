## Non-regression harness: runs every case of cases.R with a given installed version of
## blockmodels and saves the results.
##
## Usage (from the root of the package):
##   OPENBLAS_NUM_THREADS=1 Rscript dev/perf/run.R <library of the installed version> <label> [nb cores]
## writes dev/perf/results/<label>.rds
##
## Install the version to test with `R CMD INSTALL --preclean -l <lib> .` (optimized build).
## For each case:
##   - "em": one EM (dispatcher) from a fixed noisy initialization with the true number of
##     blocks, and one "quality" call (a single M step, as used to screen initializations);
##   - "estimate": the whole exploration ($estimate()), Q up to 5.

args  <- commandArgs(TRUE)
lib   <- args[1]
label <- args[2]
cores <- if (length(args) > 2) as.integer(args[3]) else 1L
out_dir <- file.path("dev", "perf", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

suppressMessages(library(blockmodels, lib.loc = lib))
ns <- asNamespace("blockmodels")
source(file.path("dev", "perf", "cases.R"))

## the posterior probabilities of a membership, from the C++ (a list) or from R (a reference
## class object)
memberships_of <- function(mem) {
  if (is.null(mem)) return(NULL)
  if (is.list(mem)) return(if (!is.null(mem$Z1)) list(Z1 = mem$Z1, Z2 = mem$Z2) else list(Z = mem$Z))
  if (is(mem, "LBM")) list(Z1 = mem$Z1, Z2 = mem$Z2) else list(Z = mem$Z)
}

run_case <- function(k) {
  name <- names(cases)[k]
  set.seed(1000 + k)
  case <- cases[[k]]()
  m <- case$model()
  Q <- 3
  init <- if (case$membership == "LBM") {
    getRefClass("LBM")(classif = list(noisy(case$z1, Q), noisy(case$z2, Q)),
                       row_covar = m$nodes_covariates[["row"]], col_covar = m$nodes_covariates[["col"]])
  } else {
    getRefClass(case$membership)(classif = noisy(case$z1, Q), nodes_covar = m$nodes_covariates[["node"]])
  }
  em <- tryCatch({
    t_em <- system.time(r <- ns$dispatcher(m$membership_name, init$to_cc(), m$model_name, m$network_to_cc(), TRUE))[["elapsed"]]
    t_q  <- system.time(rq <- ns$dispatcher(m$membership_name, init$to_cc(), m$model_name, m$network_to_cc(), FALSE))[["elapsed"]]
    list(PL = r$PL, H = r$H, model = r$model, membership = memberships_of(r$membership),
         PL_quality = rq$PL, time = t_em, time_quality = t_q)
  }, error = function(e) list(error = conditionMessage(e)))
  est <- tryCatch({
    t_est <- system.time(capture.output(m$estimate()))[["elapsed"]]
    list(ICL = m$ICL, PL = m$PL, H = m$H, model_parameters = m$model_parameters,
         memberships = lapply(m$memberships, function(x) memberships_of(x)), time = t_est)
  }, error = function(e) list(error = conditionMessage(e)))
  list(name = name, em = em, estimate = est)
}

t0 <- Sys.time()
res <- parallel::mclapply(seq_along(cases), run_case, mc.cores = cores, mc.preschedule = FALSE)
names(res) <- names(cases)
out <- list(label = label, lib = lib,
            commit = tryCatch(system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE), error = function(e) NA),
            date = Sys.time(), elapsed = as.numeric(difftime(Sys.time(), t0, units = "mins")),
            results = res)
saveRDS(out, file.path(out_dir, paste0(label, ".rds")))
errors <- sum(sapply(res, function(r) !is.null(r$em$error) || !is.null(r$estimate$error)))
cat(sprintf("%s: %d cases, %.1f min, %d with errors\n", label, length(res), out$elapsed, errors))
