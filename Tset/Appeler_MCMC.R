library(GeoNonStat)

# Synthetic data simulation

set.seed(2)
nobs = 30000
nlocs = 15000
observed_locs = cbind(runif(nlocs), runif(nlocs))[c(seq(nlocs), sample(seq(nlocs), nobs - nlocs, T)),]

vecchia_approx = createVecchia(observed_locs, m = 6)
set.seed(2)


X_sd <- 1e4

X = X_sd * as.data.frame(cbind(vecchia_approx$locs[vecchia_approx$locs_match,1], vecchia_approx$observed_locs[,1] + rnorm(nrow(observed_locs)), rnorm(nrow(observed_locs)), rnorm(nrow(observed_locs))))

PP_range = createPP(vecchia_approx, matern_range = .5, plot = F)
PP_noise = createPP(vecchia_approx, matern_range = .2)

gns_simulator = createGnsSimulator(
  vecchia_approx = vecchia_approx,
  X = X, 
  noise_X = X, noise_PP = PP_noise, 
  range_X = NULL,range_PP = PP_range, 
  anisotropic = T, matern_smoothness = 1.5
)


field_log_var=  4
# case with nice non-stationarity and little noise. 
range_log_scale = c(-1, -0)
noise_intercept = -1
noise_PP_log_var = -.5
# case with no non-stationarity and little noise. 
# case with nice non-stationarity and crazy noise. 
# case with no non-stationarity and crazy noise. 
coeff_list = createGnsSimulatorParameters(
  gns_simulator, range_PP_log_var =range_log_scale, 
  noise_intercept = noise_intercept, noise_PP_log_var = noise_PP_log_var, 
  field_log_var = field_log_var)
coeff_list$range_X_coeff[] = 0
#coeff_list$range_PP_coeff[] = 0
coeff_list$range_X_coeff[1,1] = -3.5
coeff_list$noise_X_coeff[-1] = rnorm(4) / X_sd
coeff_list$X_coeff[-1] = rnorm(4) / X_sd
set.seed(2)
fake_data = simulateGnsData(gns_simulator = gns_simulator, gns_params = coeff_list)
plotPointillistPainting(vecchia_approx$locs, fake_data$hidden_fields$latent_field, cex= .7, pch= 15)

plotPointillistPainting(vecchia_approx$observed_locs, fake_data$observed$observed_field, cex= 1, pch= 15)

plotPointillistPainting(vecchia_approx$observed_locs, fake_data$hidden_fields$log_noise_var_field, cex= 1, pch= 15)

# Model initialization

geo_non_stat = GeoNonStat(
  vecchia_approx = vecchia_approx, 
  data_list = list(
    observed_field= fake_data$observed$observed_field, 
    X = X, noise_X = X),
  matern_smoothness = 1.5, anisotropic = T, 
  n_chains = 3, 
  noise_PP = PP_noise,
  range_PP = PP_range
)
summary(geo_non_stat)


# dark stuff

# 
# # # # # ### # #Run MCMC chain for 40 iterations
#    list2env(geo_non_stat, environment())
#    state = geo_non_stat$states$chain_1
#    #state$params$range_log_scale[1] = 0
#    #state$params$range_log_scale[2] = -3
#    num_threads = 10
#    n_iterations = 300
#    iter_start = 1
#    iter = 1
#    seed=  1
#    range_X = covariates$range_X
#    noise_X = covariates$noise_X
# 
#    samples = runOneChainMcmc(
#     covariates = covariates, observed_field = observed_field,
#     hierarchical_model = hierarchical_model, vecchia_approx = vecchia_approx,
#     state = state, n_iterations = 500, num_threads = 8, iter_start = 100
#    )
#  #
# plotPointillistPainting(vecchia_approx$locs, params$field, main = "sampled", pch = 16, cex=  1)
# plotPointillistPainting(vecchia_approx$locs, fake_data$latent_field, main = "true", pch = 16, cex=  1)
# plotPointillistPainting(vecchia_approx$observed_locs, log(samples$state$stuff$noise_var), main = "sampled log noise var", pch = 16, cex=  1)
# plotPointillistPainting(vecchia_approx$observed_locs, fake_data$log_noise_var_field, main = "true log noise var", pch = 16, cex=  1)
#  
# plot(params$field, fake_data$latent_field)
# abline(a=0, b=1)
#  
# par(mar = rep(2, 4))
#  par(mfrow = c(3,3))
#  for(i in seq(nrow(params$range_beta))){
#    for(j in seq(ncol(params$range_beta))){
#      plot(c(rbind(coeff_list$range_X_coeff, coeff_list$range_PP_coeff)[i,j], sapply(params_records, function(x)x$range_beta[i,j])[seq(iter)]), ylab = "", main  = paste(row.names(params$range_beta)[i], c("range", "aniso 1", "aniso 2")[j]))
#      abline(h = rbind(coeff_list$range_X_coeff, coeff_list$range_PP_coeff)[i,j])
#    }}
#  
#  
#  range_log_scale_samples = rbind(range_log_scale, t(sapply(params_records, function(x)x$range_log_scale))[seq(iter-1),])
#  plot(range_log_scale_samples[,1], main = "range log scale")
#  abline(h = range_log_scale[1])
#  plot(range_log_scale_samples[,2], main = "aniso log scale")
#  abline(h = range_log_scale[2])
#  
#  noise_log_scale_samples = c(noise_PP_log_var, sapply(params_records, function(x)x$noise_log_scale)[seq(iter/10, iter-1)])
#  plot(noise_log_scale_samples, main = "noise log scale")
#  abline(h = noise_PP_log_var)
#  
#  plot(c(coeff_list$noise_X_coeff[1], sapply(params_records, function(x)x$noise_beta[1])[seq(iter/10, iter-1)]), main = "noise intercept")
#  abline(h = coeff_list$noise_X_coeff[1])
#  for(i in c(1,2,20, 50, 100, 250, 500, 800)){
#  plot(c(coeff_list$noise_PP_coeff[i], sapply(params_records, function(x)x$noise_beta[i+1])[seq(iter-1)]), main = paste("noise PP", i))
#  abline(h = coeff_list$noise_PP_coeff[i])
#  abline(h = 0)
#  }
#  
#  
#  field_log_var_samples = c(field_log_var, sapply(params_records, function(x)x$field_log_var)[seq(iter/10, iter-1)])
#  plot(field_log_var_samples, main = "field log var")
#  abline(h = field_log_var)




# parallel run

future::plan(strategy = "multisession", workers = 3)
geo_non_stat = GeoNonStatMcmc(
  object = geo_non_stat, 
  n_threads_per_chain = 7, 
  n_iterations = 100)


plotRecords(geo_non_stat, keep = "noise_beta", burn_in = .0)
plotRecords(geo_non_stat, keep = "noise_log_scale", burn_in = .0)
plotRecords(geo_non_stat, keep = "range_beta", burn_in = .0)
plotRecords(geo_non_stat, keep = "range_log_scale", burn_in = .0)
plotRecords(geo_non_stat, keep = "field_log_var", burn_in = .0)
print("DOOOONE")

# Estimation

estimation <- estimate(object = geo_non_stat)
plotEstimation(object = geo_non_stat, estimation = estimation,
                         which_parameter = "field", which_summary = "mean")
plotEstimation(object = geo_non_stat, estimation = estimation,
                         which_parameter = "field", which_summary = "sd")
plotEstimation(object = geo_non_stat, estimation = estimation,
                         which_parameter = "noise_PP", which_summary = "mean")
plotEstimation(object = geo_non_stat, estimation = estimation,
                         which_parameter = "noise_log_var", which_summary = "mean")
plotEstimation(object = geo_non_stat, estimation = estimation,
                         which_parameter = "range", which_summary = "mean")
dev.off()
plot(fake_data$hidden_fields$log_range_field[,1], estimation$summaries$at_observed_locs$range[,"mean"])
abline(a=0, b=1)
plot(fake_data$hidden_fields$log_range_field[,2], estimation$summaries$at_observed_locs$aniso1[,"mean"])
abline(a=0, b=1)
plot(fake_data$hidden_fields$log_range_field[,3], estimation$summaries$at_observed_locs$aniso2[,"mean"])
abline(a=0, b=1)

# new_locs <- as.matrix(expand.grid(seq(0, 1, .005), seq(0, 1, .005)))
# new_X <- as.data.frame(
#   cbind(new_locs[,1], new_locs[,1]+ rnorm(nrow(new_locs)), 
#         rnorm(nrow(new_locs)), rnorm(nrow(new_locs))))
# new_locs_small <- as.matrix(expand.grid(seq(.1, .9, .1), seq(.1, .9, .1)))
# new_X_small <- as.data.frame(
#   cbind(new_locs[,1], new_locs[,1]+ rnorm(nrow(new_locs)), 
#         rnorm(nrow(new_locs)), rnorm(nrow(new_locs))))
# 
# 
# 
# new_data_lists <- list(
#   prediction_grid1 = list("locs"  = new_locs, "X" = new_X, "noise_X" = new_X),
#   prediction_grid2 = list("locs"  = new_locs, "X" = new_X, "noise_X" = new_X),
#   ellipse_grid = list("locs"  = new_locs_small, "X" = new_X_small, "noise_X" = new_X_small)
#   )
# 
# burn_in = .3
# num_threads = 5
# 
# prediction <- predict.GeoNonStat(new_data_lists = new_data_lists,
#   object = geo_non_stat, num_threads = 5, burn_in = .2
# )
# 
# # plotting noise variance predictions
# plotPrediction(prediction_block = prediction$prediction_grid1, 
#                          which_parameter = "field", which_summary = "mean")
# drawEllpises(object = geo_non_stat, prediction_block = prediction$ellipse_grid, 
#              correlation_level = .5)


prediction <- predict.GeoNonStat(
  new_data_lists = 
    list(
      "pred_at_observed_locs" = list(
        "observed_locs" = vecchia_approx$observed_locs,
        "data_list" = list(
          observed_field= fake_data$observed$observed_field, 
          X = X, noise_X = X))
    ), 
  object = geo_non_stat, num_threads = 5, burn_in = .3
)

plot(
  prediction$pred_at_observed_locs$summaries$field[,"mean"],
  estimation$summaries$at_observed_locs$field[,"mean"])
abline(a=0, b=1)

plot(
  prediction$pred_at_observed_locs$summaries$field[,"sd"],
  estimation$summaries$at_observed_locs$field[,"sd"])
abline(a=0, b=1)

plot(
  prediction$pred_at_observed_locs$summaries$range[,"mean"],
  estimation$summaries$at_observed_locs$range[,"mean"])
abline(a=0, b=1)

