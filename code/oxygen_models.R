# Gaussian Arrhenius models and their parametric bootstrap, on the observed rate scale.
# Called by run_analysis.py after checking all selected recordings and matched blanks.
CONFIG <- list(reference_temperature_c = 23, boltzmann_eV_K = 8.617333262e-5,
               scale_factor = 1000, seed = 20261030L,
               bootstrap_tests = 1999L, bootstrap_ci = 1999L)

# Original-response Gaussian Arrhenius model with food-specific residual SD.
# All nested comparisons keep the SAME variance groups and observations.

arrhenius_x <- function(temp_c, config) {
  (1 / (config$reference_temperature_c + 273.15) -
     1 / (temp_c + 273.15)) / config$boltzmann_eV_K
}

group_data <- function(d, grouping, config) {
  if (!identical(grouping, "original4")) stop("This analysis uses the four original food levels only")
  labels <- as.character(d$food_portions_day)
  levels <- c("0", "1", "2", "6")
  d$food <- factor(labels, levels = levels)
  if (anyNA(d$food) || !all(table(d$food) > 0)) stop("Missing or invalid food level")
  d$x <- arrhenius_x(d$temperature_c, config)
  d$y <- d$oxygen_umol_min_g_wet * config$scale_factor
  attr(d, "scale_factor") <- config$scale_factor
  d
}

design_matrix <- function(d, kind) {
  G <- model.matrix(~ 0 + food, d)
  colnames(G) <- paste0("a_", levels(d$food))
  if (kind == "full") {
    GX <- G * d$x
    colnames(GX) <- paste0("E_", levels(d$food))
    return(cbind(G, GX))
  }
  if (kind == "shared_E") return(cbind(G, E_common = d$x))
  if (kind == "no_temperature") return(G)
  if (kind == "no_food") return(cbind(a_common = 1, E_common = d$x))
  if (kind == "cell_means") {
    cell <- interaction(d$food, d$temperature_c, drop = TRUE)
    return(model.matrix(~ 0 + cell))
  }
  stop("Unknown model kind")
}

# Profile sigma_g^2 = RSS_g / n_g; theta describes the mean, not the variance.
likelihood_parts <- function(theta, Z, y, index, response = "original") {
  eta <- as.vector(Z %*% theta)
  mu <- if (response == "original") exp(eta) else eta
  r <- y - mu
  n <- lengths(index)
  rss <- vapply(index, function(i) sum(r[i]^2), numeric(1))
  if (any(!is.finite(rss)) || any(rss <= 1e-20)) {
    return(list(nll = 1e100, gradient = rep(0, ncol(Z))))
  }
  variance <- rss / n
  v_row <- numeric(length(y))
  for (g in seq_along(index)) v_row[index[[g]]] <- variance[g]
  derivative <- if (response == "original") mu else rep(1, length(y))
  gradient <- as.vector(crossprod(Z, -r * derivative / v_row))
  list(nll = sum(n / 2 * (log(2 * pi) + 1 + log(variance))),
       gradient = gradient, mu = mu, sd = sqrt(v_row), variance = variance)
}

# Exact conditional intercept for a fixed E. This profiles the SAME likelihood
# as the joint optimizer, reducing full/shared-E fits to one-dimensional searches.
profile_food <- function(E, y, x, response = "original") {
  if (response == "original") {
    v <- exp(E * x)
    A <- sum(y * v) / sum(v^2)
    if (!is.finite(A) || A <= 0) return(list(nll = 1e100, score = NA_real_, a = NA_real_))
    a <- log(A)
    mu <- A * v
    derivative <- mu * x
  } else {
    a <- mean(y - E * x)
    mu <- a + E * x
    derivative <- x
  }
  residual <- y - mu
  rss <- sum(residual^2)
  if (!is.finite(rss) || rss <= 1e-20) return(list(nll = 1e100, score = NA_real_, a = a))
  list(nll = length(y) / 2 * (log(2 * pi) + 1 + log(rss / length(y))),
       score = -length(y) * sum(residual * derivative) / rss, a = a)
}

minimize_profile <- function(profile, label) {
  grid <- seq(-16, 16, by = 1)
  evaluated <- lapply(grid, profile)
  values <- vapply(evaluated, `[[`, numeric(1), "nll")
  scores <- vapply(evaluated, `[[`, numeric(1), "score")
  objective <- function(E) profile(E)$nll
  score <- function(E) profile(E)$score
  candidates <- grid
  # Score roots bracket stationary minima. Optimizations also guard against a
  # grid interval containing more than one stationary point or undefined scores.
  for (i in seq_len(length(grid) - 1L)) {
    if (is.finite(scores[i]) && is.finite(scores[i + 1L]) &&
        scores[i] <= 0 && scores[i + 1L] >= 0) {
      root <- uniroot(score, c(grid[i], grid[i + 1L]), tol = 1e-11,
                      maxiter = 1000, check.conv = TRUE)$root
      candidates <- c(candidates, root)
    }
  }
  valleys <- which(values[2:32] <= values[1:31] & values[2:32] <= values[3:33] & values[2:32] < 1e90) + 1L
  for (i in valleys) {
    candidates <- c(candidates, optimize(objective, c(grid[i - 1L], grid[i + 1L]), tol = 1e-10)$minimum)
  }
  candidates <- c(candidates, optimize(objective, c(-16, 16), tol = 1e-10)$minimum)
  candidates <- unique(candidates)
  evaluated <- lapply(candidates, profile)
  values <- vapply(evaluated, `[[`, numeric(1), "nll")
  scores <- vapply(evaluated, `[[`, numeric(1), "score")
  valid <- which(is.finite(values) & values < 1e90 & is.finite(scores))
  if (!length(valid)) stop(paste("No finite profile-likelihood solution:", label))
  # Prefer the stationary solution when likelihoods tie at numerical precision.
  tied <- valid[values[valid] <= min(values[valid]) + 1e-10]
  best <- tied[which.min(abs(scores[tied]))]
  E <- candidates[best]
  if (abs(E) >= 16 - 1e-5) stop(sprintf("Profile fit reached E boundary: %s; E=%.10g", label, E))
  nearby <- pmax(-16, pmin(16, E + c(-1e-4, 1e-4)))
  if (any(vapply(nearby, objective, numeric(1)) < values[best] - 1e-8)) {
    stop(paste("Profile solution failed local likelihood check:", label))
  }
  list(E = E, nll = values[best], score = scores[best])
}

profile_mean_parameters <- function(d, y, kind, response) {
  index <- split(seq_len(nrow(d)), d$food, drop = TRUE)
  one <- function(E, g) profile_food(E, y[index[[g]]], d$x[index[[g]]], response)
  if (kind == "full") {
    E <- vapply(seq_along(index), function(g) {
      minimize_profile(function(e) one(e, g), paste("full", response, "food", names(index)[g]))$E
    }, numeric(1))
  } else {
    joint <- function(E) {
      p <- lapply(seq_along(index), function(g) one(E, g))
      list(nll = sum(vapply(p, `[[`, numeric(1), "nll")),
           score = sum(vapply(p, `[[`, numeric(1), "score")))
    }
    E <- rep(minimize_profile(joint, paste("shared_E", response))$E, length(index))
  }
  a <- vapply(seq_along(index), function(g) one(E[g], g)$a, numeric(1))
  if (any(!is.finite(a)) || any(abs(a) >= 30 - 1e-5)) stop("Profile intercept reached numerical boundary")
  c(a, if (kind == "full") E else E[1])
}

fit_model <- function(d, kind, response = "original") {
  Z <- design_matrix(d, kind)
  index <- split(seq_len(nrow(d)), d$food, drop = TRUE)
  y <- if (response == "original") d$y else log(d$y)
  if (any(!is.finite(y))) stop("Non-finite model response")
  G <- nlevels(d$food)
  # Saturated diagnostic means are unrestricted Gaussian cell means. A simulated
  # cell average may be negative; it must not be discarded or forced positive.
  mean_link <- if (kind == "cell_means") "identity" else response
  # Bootstrap Gaussian draws may be negative. They must NOT be truncated or dropped.
  # log(max(y, small)) is used ONLY for an optimizer start, never for the likelihood.
  target <- if (response == "original") log(pmax(y, 0.01)) else y
  start <- as.vector(qr.solve(Z, target))
  names(start) <- colnames(Z)
  objective <- function(theta) likelihood_parts(theta, Z, y, index, mean_link)$nll
  gradient <- function(theta) likelihood_parts(theta, Z, y, index, mean_link)$gradient

  # Exact maximizers for group constants and saturated cell means, and for
  # the full log-response model (each group's ordinary least-squares fit).
  exact <- kind %in% c("no_temperature", "cell_means") ||
    (response == "log" && kind == "full")
  optimizer <- "closed_form"
  if (!exact && kind %in% c("full", "shared_E")) {
    theta <- profile_mean_parameters(d, y, kind, response)
    names(theta) <- colnames(Z)
    optimizer <- "profile_grid_roots_and_Brent"
  } else if (exact) {
    theta <- as.vector(qr.solve(Z, y))
    if (mean_link == "original") {
      if (any(theta <= 0)) stop("Non-positive mean at parameter boundary")
      theta <- log(theta)
    }
    names(theta) <- colnames(Z)
  } else {
    is_E <- grepl("^E_", colnames(Z))
    lower <- ifelse(is_E, -16, -30)
    upper <- ifelse(is_E, 16, 30)
    flat_start <- start
    flat_start[is_E] <- 0
    starts <- list(start, flat_start)
    candidates <- lapply(starts, function(s) {
      tryCatch(nlminb(start = pmax(lower + 0.01, pmin(upper - 0.01, s)),
                      objective = objective, gradient = gradient,
                      lower = lower, upper = upper,
                      control = list(iter.max = 1500, eval.max = 3000,
                                     rel.tol = 1e-11, x.tol = 1e-10)),
               error = function(e) list(error = conditionMessage(e)))
    })
    acceptable <- function(a) is.null(a$error) && !is.null(a$convergence) && a$convergence == 0 &&
                     is.finite(a$objective) && a$objective < 1e90 &&
                     max(abs(gradient(a$par))) < 1e-3 &&
                     all(a$par > lower + 1e-5 & a$par < upper - 1e-5)
    good <- vapply(candidates, acceptable, logical(1))
    if (!any(good)) {
      # A different algorithm is a fallback, not a relaxation of fit checks.
      fallback <- lapply(starts, function(s) tryCatch({
        a <- optim(pmax(lower + 0.01, pmin(upper - 0.01, s)), objective, gradient,
                   method = "L-BFGS-B", lower = lower, upper = upper,
                   control = list(maxit = 3000, factr = 100, pgtol = 1e-7))
        list(par = a$par, objective = a$value, convergence = a$convergence, message = a$message)
      }, error = function(e) list(error = conditionMessage(e))))
      candidates <- c(candidates, fallback)
      good <- vapply(candidates, acceptable, logical(1))
    }
    if (!any(good)) {
      details <- vapply(seq_along(candidates), function(j) {
        a <- candidates[[j]]
        if (!is.null(a$error)) return(paste("candidate", j, "error:", a$error))
        sprintf("candidate %d: convergence=%s, nll=%.10g, max_gradient=%.5g, boundary=%s, message=%s",
                j, a$convergence, a$objective, max(abs(gradient(a$par))),
                any(a$par <= lower + 1e-5 | a$par >= upper - 1e-5),
                paste(a$message, collapse = " "))
      }, character(1))
      stop(paste(c(paste("Optimizer rejected:", kind, response), details), collapse = "\n"))
    }
    methods <- c(rep("nlminb", 2), rep("L-BFGS-B", max(0, length(candidates) - 2)))
    methods <- methods[good]
    candidates <- candidates[good]
    best_index <- which.min(vapply(candidates, `[[`, numeric(1), "objective"))
    best <- candidates[[best_index]]
    theta <- best$par
    names(theta) <- colnames(Z)
    optimizer <- methods[best_index]
  }
  parts <- likelihood_parts(theta, Z, y, index, mean_link)
  if (!is.finite(parts$nll) || parts$nll > 1e90) stop("Invalid likelihood")
  # Density-scale correction for y_scaled = 1000 * original rate.
  # Lognormal likelihood additionally has the log(y_original) Jacobian.
  nll_original <- if (response == "original") {
    parts$nll - nrow(d) * log(attr(d, "scale_factor"))
  } else parts$nll + sum(log(d$oxygen_umol_min_g_wet))
  k <- length(theta) + G
  list(kind = kind, response = response, theta = theta, Z = Z,
       nll = parts$nll, nll_original = nll_original,
       mu = parts$mu, sd = parts$sd, variance = parts$variance,
       k = k, n = nrow(d), AIC = 2 * nll_original + 2 * k,
       optimizer = optimizer, max_gradient = max(abs(parts$gradient)),
       food_levels = levels(d$food), scale_factor = attr(d, "scale_factor"))
}

fit_set <- function(d, response = "original") {
  kinds <- c("full", "shared_E", "no_temperature", "no_food", "cell_means")
  fits <- setNames(lapply(kinds, function(k) fit_model(d, k, response)), kinds)
  for (k in c("shared_E", "no_temperature", "no_food")) {
    if (fits$full$nll > fits[[k]]$nll + 1e-6) stop("Nested likelihood ordering failed")
  }
  if (fits$cell_means$nll > fits$full$nll + 1e-6) stop("Lack-of-fit nesting failed")
  fits
}

full_parameters <- function(fit) {
  stopifnot(fit$kind == "full")
  G <- length(fit$food_levels)
  data.frame(food_group = fit$food_levels,
             rate23_umol_min_g_wet = exp(fit$theta[seq_len(G)]) / fit$scale_factor,
             E_eV = fit$theta[G + seq_len(G)],
             residual_SD = sqrt(fit$variance) /
               (if (fit$response == "original") fit$scale_factor else 1),
             response_model = fit$response, row.names = NULL)
}

predict_full <- function(fit, temp_c, food, config) {
  p <- full_parameters(fit)
  j <- match(as.character(food), p$food_group)
  if (anyNA(j)) stop("Unknown prediction food level")
  p$rate23_umol_min_g_wet[j] * exp(p$E_eV[j] * arrhenius_x(temp_c, config))
}

lr_value <- function(null, alternative) {
  lr <- 2 * (null$nll - alternative$nll)
  if (!is.finite(lr) || lr < -1e-6) stop("Invalid likelihood-ratio statistic")
  max(0, lr)
}

write_csv <- function(x, file) {
  # Explicit 17 significant digits preserve round trips for IEEE-754 doubles.
  encoded <- x
  for (j in seq_along(encoded)) {
    if (is.numeric(encoded[[j]])) {
      v <- encoded[[j]]
      encoded[[j]] <- ifelse(is.na(v), NA_character_, trimws(formatC(v, digits = 17, format = "g")))
    }
  }
  write.table(encoded, file, sep = ",", row.names = FALSE, col.names = TRUE,
              quote = TRUE, na = "", fileEncoding = "UTF-8", qmethod = "double")
}

test_definitions <- function() {
  data.frame(
    test = c("temperature_overall", "food_overall", "temperature_by_food", "arrhenius_lack_of_fit"),
    null = c("no_temperature", "no_food", "shared_E", "full"),
    alternative = c("full", "full", "full", "cell_means"),
    hypothesis = c("All food-specific E values are zero",
                   "All food groups have the same A and E (variance may differ)",
                   "All food groups have the same E (A may differ)",
                   "Arrhenius means fit the temperature-by-food cell means"),
    family = c(rep("three_scientific_tests", 3), "model_diagnostic"),
    stringsAsFactors = FALSE
  )
}

run_lrt_bootstrap <- function(d, fits, config, out, seed_offset = 0L) {
  definitions <- test_definitions()
  result <- definitions
  result$LR <- result$df <- result$p_chisq_reference <- result$p_bootstrap <-
    result$p_holm <- result$monte_carlo_se <- NA_real_
  result$B <- config$bootstrap_tests
  result$failed_replicates <- 0L
  for (j in seq_len(nrow(definitions))) {
    null <- fits[[definitions$null[j]]]
    alternative <- fits[[definitions$alternative[j]]]
    observed <- lr_value(null, alternative)
    df <- alternative$k - null$k
    if (df <= 0) stop("Invalid nested model degrees of freedom")
    set.seed(config$seed + seed_offset + j)
    values <- numeric(config$bootstrap_tests)
    for (b in seq_along(values)) {
      sim <- d
      sim$y <- rnorm(nrow(d), mean = null$mu, sd = null$sd)
      # Negative simulated values are allowed by the Gaussian observation model.
      # The observed-input positive-rate check is deliberately not repeated here.
      ans <- tryCatch({
        fn <- fit_model(sim, definitions$null[j])
        fa <- fit_model(sim, definitions$alternative[j])
        lr_value(fn, fa)
      }, error = function(e) e)
      if (inherits(ans, "error")) {
        saveRDS(list(test = definitions[j, ], replicate = b, data = sim,
                     completed_LR = values[seq_len(b - 1L)], seed = .Random.seed,
                     error = conditionMessage(ans)),
                file.path(out, paste0("FAILED_bootstrap_", definitions$test[j], ".rds")))
        stop(paste("Bootstrap failed; no replicates were discarded:",
                   definitions$test[j], b, conditionMessage(ans)))
      }
      values[b] <- ans
      if (b %% 200L == 0L) cat("  ", definitions$test[j], ":", b, "/", length(values), "\n")
    }
    p <- (1 + sum(values >= observed - 1e-10)) / (length(values) + 1)
    write_csv(data.frame(replicate = seq_along(values), LR = values),
              file.path(out, paste0("bootstrap_LR_", definitions$test[j], ".csv")))
    result[j, c("LR", "df", "p_chisq_reference", "p_bootstrap", "monte_carlo_se")] <-
      c(observed, df, pchisq(observed, df, lower.tail = FALSE), p,
        sqrt(p * (1 - p) / length(values)))
    cat("Finished", definitions$test[j], "\n")
  }
  result$p_holm[seq_len(3)] <- p.adjust(result$p_bootstrap[seq_len(3)], method = "holm")
  write_csv(result, file.path(out, "hypothesis_tests.csv"))
  result
}

bootstrap_intervals <- function(d, fit, config, out, seed_offset = 0L) {
  G <- nlevels(d$food)
  draws <- matrix(NA_real_, config$bootstrap_ci, length(fit$theta))
  colnames(draws) <- names(fit$theta)
  set.seed(config$seed + seed_offset + 90L)
  for (b in seq_len(nrow(draws))) {
    sim <- d
    sim$y <- rnorm(nrow(d), fit$mu, fit$sd)
    ans <- tryCatch(fit_model(sim, "full"), error = function(e) e)
    if (inherits(ans, "error")) {
      saveRDS(list(replicate = b, data = sim, completed_draws = draws,
                   seed = .Random.seed, error = conditionMessage(ans)),
              file.path(out, "FAILED_bootstrap_CI.rds"))
      stop(paste("CI bootstrap failed; no replicates discarded:", b, conditionMessage(ans)))
    }
    draws[b, ] <- ans$theta
    if (b %% 200L == 0L) cat("  confidence intervals:", b, "/", nrow(draws), "\n")
  }
  write_csv(data.frame(replicate = seq_len(nrow(draws)), draws, check.names = FALSE),
            file.path(out, "bootstrap_parameter_draws.csv"))
  ci <- function(x) as.numeric(quantile(x, c(0.025, 0.975), names = FALSE, type = 7))
  p <- full_parameters(fit)
  A_draw <- exp(draws[, seq_len(G), drop = FALSE]) / config$scale_factor
  E_draw <- draws[, G + seq_len(G), drop = FALSE]
  p$rate23_ci_low <- apply(A_draw, 2, ci)[1, ]
  p$rate23_ci_high <- apply(A_draw, 2, ci)[2, ]
  p$E_ci_low <- apply(E_draw, 2, ci)[1, ]
  p$E_ci_high <- apply(E_draw, 2, ci)[2, ]
  dx <- arrhenius_x(31, config) - arrhenius_x(15, config)
  p$rate_ratio_31_vs_15 <- exp(p$E_eV * dx)
  ratios <- exp(E_draw * dx)
  p$ratio31vs15_ci_low <- apply(ratios, 2, ci)[1, ]
  p$ratio31vs15_ci_high <- apply(ratios, 2, ci)[2, ]
  p$interval <- "95% pointwise parametric-bootstrap percentile; not multiplicity adjusted"
  write_csv(p, file.path(out, "arrhenius_parameters.csv"))

  grid <- expand.grid(temperature_c = seq(15, 31, length.out = 161),
                      food_group = levels(d$food), stringsAsFactors = FALSE)
  grid$mean_rate <- predict_full(fit, grid$temperature_c, grid$food_group, config)
  grid$ci_low <- grid$ci_high <- NA_real_
  for (i in seq_len(nrow(grid))) {
    g <- match(grid$food_group[i], levels(d$food))
    pred <- A_draw[, g] * exp(E_draw[, g] * arrhenius_x(grid$temperature_c[i], config))
    limits <- ci(pred)
    grid$ci_low[i] <- limits[1]
    grid$ci_high[i] <- limits[2]
  }
  write_csv(grid, file.path(out, "predictions_mean_95CI.csv"))
  contrasts <- do.call(rbind, lapply(2:G, function(g) {
    values <- A_draw[, g] / A_draw[, 1]
    limits <- ci(values)
    data.frame(comparison = paste0(levels(d$food)[g], " vs 0"), temperature_c = 23,
               rate_ratio = p$rate23_umol_min_g_wet[g] / p$rate23_umol_min_g_wet[1],
               ci_low = limits[1], ci_high = limits[2],
               interpretation = "Descriptive, pointwise 95% CI; not a multiplicity-adjusted test")
  }))
  write_csv(contrasts, file.path(out, "food_rate_ratios_at23.csv"))
  list(parameters = p, grid = grid, contrasts = contrasts, draws = draws)
}



main <- function() {
  args <- commandArgs(TRUE)
  endpoint <- read.csv(args[1], na.strings = c("", "NA"))
  basis <- args[2]
  out <- args[3]
  if (!dir.exists(out)) dir.create(out, recursive = TRUE)
  column <- switch(basis, wet_mass = "oxygen_umol_min_g_wet",
                   saturation50 = "oxygen_floor50", per_survivor = "oxygen_per_mussel",
                   estimated_dry_mass = "oxygen_per_est_g_dry", stop("Unknown oxygen basis"))
  d <- endpoint[is.finite(endpoint[[column]]), , drop = FALSE]
  d$oxygen_umol_min_g_wet <- d[[column]]
  stopifnot(all(d$oxygen_umol_min_g_wet > 0), !anyDuplicated(d$unit_id))
  d <- group_data(d, "original4", CONFIG)
  fits <- fit_set(d)
  tests <- run_lrt_bootstrap(d, fits, CONFIG, out, seed_offset = 1000L)
  if (basis == "wet_mass") {
    bootstrap_intervals(d, fits$full, CONFIG, out, seed_offset = 1000L)
    lf <- fit_set(d, response = "log")
    defs <- test_definitions()
    defs$df <- tests$df
    defs$LR <- mapply(function(a,b) lr_value(lf[[a]], lf[[b]]), defs$null, defs$alternative)
    defs$p_raw <- pchisq(defs$LR, defs$df, lower.tail = FALSE)
    defs$p_holm <- c(p.adjust(defs$p_raw[1:3], "holm"), NA_real_)
    write_csv(defs, file.path(out, "lognormal_tests.csv"))
    welch <- do.call(rbind, lapply(split(d, d$temperature_c), function(z) {
      w <- oneway.test(oxygen_umol_min_g_wet ~ food, z)
      data.frame(temperature_c = z$temperature_c[1], n = nrow(z), F = unname(w$statistic),
                 df1 = w$parameter[1], df2 = w$parameter[2], p_raw = w$p.value)
    }))
    welch$p_holm <- p.adjust(welch$p_raw, "holm")
    write_csv(welch, file.path(out, "welch_by_temperature.csv"))
    capture.output(sessionInfo(), file = file.path(out, "R_session.txt"))
  } else {
    par <- full_parameters(fits$full)
    names(par)[names(par) == "rate23_umol_min_g_wet"] <- "rate23_in_basis_units"
    write_csv(par, file.path(out, "arrhenius_parameters.csv"))
  }
  write_csv(data.frame(unit_id = d$unit_id, temperature_c = d$temperature_c,
                       food_portions_day = d$food_portions_day, rate = d$oxygen_umol_min_g_wet),
            file.path(out, "model_input.csv"))
}
main()
