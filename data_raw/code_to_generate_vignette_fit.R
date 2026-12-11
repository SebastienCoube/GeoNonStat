# Generates inst/extdata/vignette_fit.rds, the pre-computed MCMC results used
# by vignettes/Vignette.Rmd (the MCMC is too long to run during R CMD check).
#
# Run from the package root:
#   devtools::load_all(); source("data_raw/code_to_generate_vignette_fit.R")
#
# The data and the GeoNonStat object are created by running the code of the
# vignette itself (every chunk before the "plan" chunk), so the object rebuilt
# in the vignette is exactly the one fitted here.


# Pour SEB : pour regénérer les données :
# Modifier le code de la vignette + le code ci-dessous en fonction. 
# Exécuter ce fichier
# Re-build le package (Build > More > clean and install)
# Regénérer la vignette

# 1. Setup: run the vignette code up to the "plan" chunk -----------------------
vignette_code <- knitr::purl("vignettes/Vignette.Rmd", output = tempfile(),
                             quiet = TRUE, documentation = 1)
vignette_code <- readLines(vignette_code)
plan_line <- grep("^## ----plan", vignette_code)
eval(parse(text = vignette_code[seq_len(plan_line - 1)]))

# 2. MCMC -------------------------------------------------------------------
if (parallelly::supportsMulticore()) {
  future::plan(future::multicore, workers = 4)
} else {
  future::plan(future::multisession, workers = 4)
}
set.seed(1)
myobj <- GeoNonStatMcmc(myobj, n_iterations = 100, n_threads_per_chain = 2)
#save(myobj, file="data_raw/vignette_fit_checkpoint.Rdata")
# myobj <- automaticMcmc(
#   myobj,
#   n_threads_per_chain = 2,
#   iter_per_step = 200,
#   satisfying_ESS = 100,
#   satisfying_Gelman_Rubin = 1.1,
#   save_checkpoint_model = "data_raw/vignette_fit_checkpoint.rds"
# )
future::plan(future::sequential)

# 3. Estimation and prediction (same code as the vignette) --------------------
myest <- estimate(myobj)

grid_locs <- as.matrix(expand.grid(seq(.05, .95, .1), seq(.05, .95, .1)))
grid_X <- data.frame(X1 = grid_locs[, 1], X2 = 0, X3 = 0)
grid <- list(observed_locs = grid_locs,
             data_list = list(X = grid_X, noise_X = grid_X))
predictions <- predict(
  myobj,
  new_data_lists = list(testclose = traintest$test_close,
                        testfar = traintest$test_far,
                        grid = grid),
  num_threads = 2
)

# 4. Save --------------------------------------------------------------------
# The whole object is far too big for a package (> 60 MB): only the records of
# the high-level parameters (without the latent field) are kept, for
# plotRecords() and mcmcDiags().
records_nofield <- lapply(myobj$records, function(chain) {
  lapply(chain, function(iteration) iteration[names(iteration) != "field"])
})

vignette_fit <- list(
  records = records_nofield,
  estimation = myest,
  predictions = predictions
)
dir.create("inst/extdata", recursive = TRUE, showWarnings = FALSE)
saveRDS(vignette_fit, "inst/extdata/vignette_fit.rds", compress = "xz")
cat("inst/extdata/vignette_fit.rds:",
    round(file.size("inst/extdata/vignette_fit.rds") / 1e6, 2), "MB\n")
