fit_lm <- function(formula, data) {
  # Data are explicit; avoid storing the surrounding interactive session in RDS.
  environment(formula) <- baseenv()
  m <- stats::lm(formula, data = data, na.action = na.fail)
  if (m$rank != ncol(model.matrix(m)) || df.residual(m) <= 0 ||
      !is.finite(deviance(m)) || deviance(m) <= 0) {
    stop("Model is rank-deficient or has no positive residual variance; review the input.")
  }
  m
}

fit_models <- function(d) {
  forms <- list(no_temperature = y ~ food, common_linear = y ~ food + x,
    common_quadratic = y ~ food + x + I(x^2),
    food_specific_linear = y ~ food * x,
    food_specific_quadratic = y ~ food * (x + I(x^2)),
    categorical = y ~ temp * food, additive = y ~ temp + food,
    no_food = y ~ temp)
  lapply(forms, function(f) fit_lm(f, d))
}

nest_test <- function(small, big, test) {
  stopifnot(identical(rownames(model.frame(small)), rownames(model.frame(big))),
            big$rank > small$rank)
  Xs <- model.matrix(small); Xb <- model.matrix(big)
  if (max(abs(qr.resid(qr(Xb), Xs))) > 1e-7) stop("Models are not nested.")
  q <- big$rank - small$rank
  ss <- deviance(small) - deviance(big)
  if (ss < -1e-10 * max(1, deviance(small))) stop("Negative nested SSE difference.")
  ss <- max(0, ss)
  Fval <- (ss / q) / (deviance(big) / df.residual(big))
  data.frame(test = test, n = nobs(big), df1 = q, df2 = df.residual(big),
    F = Fval, p_raw = pf(Fval, q, df.residual(big), lower.tail = FALSE),
    partial_eta_squared = ss / (ss + deviance(big)))
}

factor_tests <- function(fits) {
  f <- fits$categorical
  z <- rbind(nest_test(fits$no_temperature, f, "temperature_overall"),
             nest_test(fits$no_food, f, "food_overall"),
             nest_test(fits$additive, f, "temperature_by_food"))
  z$p_holm_3 <- p.adjust(z$p_raw, "holm")
  z$method <- "Nested-model OLS F"
  z$hypothesis <- c("No temperature differences at any food level",
    "No food differences at any temperature", "No categorical temperature-by-food interaction")
  z
}

new_grid <- function(temps = c(15, 19, 23, 27, 31)) {
  g <- expand.grid(temperature_c = temps, food_portions_day = c(0, 1, 2, 6))
  g$x <- g$temperature_c - 23
  g$temp <- factor(g$temperature_c, levels = c(15, 19, 23, 27, 31))
  g$food <- factor(g$food_portions_day, levels = c(0, 1, 2, 6))
  g
}

design_new <- function(m, g) {
  model.matrix(delete.response(terms(m)), data = g,
               contrasts.arg = m$contrasts, xlev = m$xlevels)
}

linear_summary <- function(m, L) {
  L <- as.matrix(L)
  est <- as.vector(L %*% coef(m))
  se <- sqrt(pmax(0, rowSums((L %*% vcov(m)) * L)))
  critical <- qt(.975, df.residual(m))
  data.frame(estimate = est, SE = se, lower95 = est - critical * se,
    upper95 = est + critical * se, df = df.residual(m),
    p_raw = 2 * pt(-abs(est / se), df.residual(m)))
}

model_comparison <- function(fits) {
  ids <- c("no_temperature", "common_linear", "common_quadratic",
           "food_specific_linear", "food_specific_quadratic", "categorical")
  z <- do.call(rbind, lapply(ids, function(id) {
    m <- fits[[id]]; n <- nobs(m); ll <- logLik(m, REML = FALSE)
    k <- attr(ll, "df")
    if (n <= k + 1) stop("AICc is undefined for this sample size and parameter count.")
    data.frame(model = id, n = n, mean_parameters = m$rank, k_including_variance = k,
      residual_df = df.residual(m), SSE = deviance(m), log_likelihood_ML = as.numeric(ll),
      AICc = -2 * as.numeric(ll) + 2 * k + 2 * k * (k + 1) / (n - k - 1),
      residual_SD = sigma(m), adjusted_R_squared = summary(m)$adj.r.squared,
      LOOCV_RMSE = sqrt(mean((residuals(m) / (1 - hatvalues(m)))^2)),
      formula = paste(deparse(formula(m)), collapse = " "))
  }))
  z$delta_AICc <- z$AICc - min(z$AICc)
  z$AICc_weight <- exp(-z$delta_AICc / 2) / sum(exp(-z$delta_AICc / 2))
  z[order(z$AICc), ]
}

marginals <- function(m, variable) {
  g <- new_grid(); X <- design_new(m, g)
  lev <- levels(g[[variable]])
  L <- do.call(rbind, lapply(lev, function(v) colMeans(X[g[[variable]] == v, , drop = FALSE])))
  rownames(L) <- lev
  stats <- linear_summary(m, L)
  stats$p_raw <- NULL
  list(table = cbind(variable = variable, level = lev, stats), L = L)
}

pairwise_table <- function(m, e) {
  ix <- combn(seq_len(nrow(e$L)), 2)
  L <- t(vapply(seq_len(ncol(ix)), function(k) e$L[ix[1, k], ] - e$L[ix[2, k], ],
                numeric(ncol(e$L))))
  labels <- apply(ix, 2, function(k) paste(rownames(e$L)[k], collapse = " minus "))
  z <- cbind(contrast = labels, linear_summary(m, L))
  z$p_holm <- p.adjust(z$p_raw, "holm")
  z
}

equation_table <- function(fits, symbol = "Y") {
  ids <- c("no_temperature", "common_linear", "common_quadratic",
           "food_specific_linear", "food_specific_quadratic")
  do.call(rbind, lapply(ids, function(id) {
    m <- fits[[id]]; g <- new_grid(c(22, 23, 24)); X <- design_new(m, g)
    do.call(rbind, lapply(c(0, 1, 2, 6), function(food) {
      Xm <- X[g$food_portions_day == food & g$temperature_c == 22, ]
      X0 <- X[g$food_portions_day == food & g$temperature_c == 23, ]
      Xp <- X[g$food_portions_day == food & g$temperature_c == 24, ]
      L <- rbind(a = X0, b = (Xp - Xm) / 2, c = (Xp + Xm) / 2 - X0)
      z <- linear_summary(m, L)
      z$p_raw <- NULL
      cbind(model = id, food_portions_day = food, coefficient = rownames(L), z,
        estimated = rowSums(abs(L)) > 1e-12,
        equation_definition = paste(symbol, "= a + b*(T_C-23) + c*(T_C-23)^2"))
    }))
  }))
}

