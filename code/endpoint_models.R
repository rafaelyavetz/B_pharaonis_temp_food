# Tissue and composition models, baseline contrasts, and oxygen correlations.
args <- commandArgs(TRUE)
code_dir <- args[1]
out <- args[2]
source(file.path(code_dir, "endpoint_statistics.R"), encoding = "UTF-8")
options(contrasts = c("contr.treatment", "contr.poly"), digits = 16)
read_result <- function(name) read.csv(file.path(out, name), na.strings = c("", "NA"))
save_result <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "")
endpoint <- read_result("endpoint.csv")
baseline <- read_result("baseline.csv")
temperatures <- c(15,19,23,27,31)
foods <- c(0,1,2,6)
columns <- c(tissue = "tissue_index_g_g", protein = "protein_percent_dw", energy = "energy_CN_ash_kj_g_dw")

assert <- function(ok, msg) if (length(ok) != 1L || is.na(ok) || !ok) stop(msg, call. = FALSE)
near <- function(x, y, label, tol = 1e-9) {
  assert(length(x) == length(y) && identical(unname(is.na(x)), unname(is.na(y))), paste("Missing/length disagreement:", label))
  k <- !is.na(x)
  assert(all(abs(x[k] - y[k]) <= tol * pmax(1, abs(y[k]))), paste("Numerical disagreement:", label))
}
contrast <- function(means, variances, n, w) {
  assert(length(means) == length(w) && length(n) == length(w) && length(variances) == length(w), "Contrast dimensions differ")
  assert(all(is.finite(c(means, variances, n, w))) && all(n >= 2) && all(variances >= 0), "Invalid contrast inputs")
  v <- w^2 * variances / n
  V <- sum(v)
  assert(V > 0, "Contrast has zero sampling variance")
  df <- V^2 / sum(v^2 / (n - 1))
  estimate <- sum(w * means)
  se <- sqrt(V)
  statistic <- estimate / se
  q <- qt(0.975, df)
  c(estimate = estimate, SE = se, df = df, t = statistic,
    p_raw = 2 * pt(-abs(statistic), df),
    ci95_low = estimate - q * se, ci95_high = estimate + q * se)
}
cell_stats <- function(d) {
  cells <- expand.grid(temperature_c = c(15, 19, 23, 27, 31), food_portions_day = c(0, 1, 2, 6))
  cells <- cells[order(cells$temperature_c, cells$food_portions_day), ]
  cells$cell_id <- paste0("T", cells$temperature_c, "_F", cells$food_portions_day)
  cells$thermal_group <- ifelse(cells$temperature_c <= 23, "cool_15_23", "warm_27_31")
  # Explicit which() prevents NA indexing from introducing missing observations.
  values <- lapply(seq_len(nrow(cells)), function(i) d$tissue_index_g_g[which(d$stage == "endpoint" &
    d$temperature_c == cells$temperature_c[i] & d$food_portions_day == cells$food_portions_day[i] & !is.na(d$tissue_index_g_g))])
  cells$n <- lengths(values)
  assert(all(cells$n >= 2), "At least two valid cups are required in every temperature-food cell")
  cells$mean <- vapply(values, mean, numeric(1))
  cells$variance <- vapply(values, var, numeric(1))
  cells$SD <- sqrt(cells$variance)
  b <- d$tissue_index_g_g[d$stage == "T0"]
  assert(length(b) >= 2 && all(is.finite(b)), "T0 needs at least two complete cup means")
  baseline <- data.frame(temperature_c = NA_real_, food_portions_day = NA_real_, cell_id = "T0",
    thermal_group = "T0", n = length(b), mean = mean(b), variance = var(b), SD = sd(b))
  rbind(cells, baseline)
}
analyse <- function(d) {
  cells <- cell_stats(d)
  weights <- cbind(cool_15_23 = ifelse(cells$thermal_group == "cool_15_23", 1/12, 0),
                   warm_27_31 = ifelse(cells$thermal_group == "warm_27_31", 1/8, 0))
  rownames(weights) <- cells$cell_id
  near(colSums(weights), c(1, 1), "Endpoint weights sum to one")
  contrast_weights <- weights
  contrast_weights[cells$cell_id == "T0", ] <- -1
  results <- as.data.frame(t(vapply(seq_len(2), function(i)
    contrast(cells$mean, cells$variance, cells$n, contrast_weights[, i]), numeric(7))))
  results$comparison <- c("cool_15_23_minus_T0", "warm_27_31_minus_T0")
  results$endpoint_n <- c(sum(cells$n[cells$thermal_group == "cool_15_23"]), sum(cells$n[cells$thermal_group == "warm_27_31"]))
  results$T0_n <- cells$n[cells$cell_id == "T0"]
  results$endpoint_mean <- as.vector(crossprod(weights, cells$mean))
  results$T0_mean <- cells$mean[cells$cell_id == "T0"]
  results$percent_difference <- 100 * results$estimate / results$T0_mean
  results$p_holm_2 <- p.adjust(results$p_raw, method = "holm", n = 2)
  results <- results[, c("comparison", "endpoint_n", "T0_n", "endpoint_mean", "T0_mean",
    "estimate", "percent_difference", "SE", "df", "t", "p_raw", "p_holm_2", "ci95_low", "ci95_high")]
  # Both contrasts share the same estimated T0 mean: off-diagonal covariance is positive.
  covariance <- crossprod(contrast_weights, sweep(contrast_weights, 1, cells$variance/cells$n, "*"))
  group_w <- cbind(T0 = as.numeric(cells$cell_id == "T0"), weights)
  groups <- as.data.frame(t(vapply(seq_len(ncol(group_w)), function(i)
    contrast(cells$mean, cells$variance, cells$n, group_w[, i])[c("estimate", "SE", "df", "ci95_low", "ci95_high")], numeric(5))))
  groups$group <- colnames(group_w)
  groups$n <- c(sum(d$stage == "T0"), results$endpoint_n)
  groups <- groups[, c("group", "n", "estimate", "SE", "df", "ci95_low", "ci95_high")]
  list(cells = cells, weights = contrast_weights, results = results, groups = groups, covariance = covariance)
}

make_data <- function(column, data = endpoint) {
  d <- data[is.finite(data[[column]]), , drop = FALSE]
  d$y <- d[[column]]
  d$x <- d$temperature_c - 23
  d$temp <- factor(d$temperature_c, levels = temperatures)
  d$food <- factor(d$food_portions_day, levels = foods)
  d$cell <- interaction(d$temp, d$food, drop = TRUE)
  d
}

one_outcome <- function(column) {
  d <- make_data(column)
  fits <- fit_models(d)
  f <- fits$categorical
  additive <- rbind(nest_test(fits$no_temperature, fits$additive, "temperature"),
                    nest_test(fits$no_food, fits$additive, "food"))
  shape <- rbind(nest_test(fits$common_linear, fits$common_quadratic, "common_curvature"),
                 nest_test(fits$common_linear, fits$food_specific_linear, "food_specific_slopes"),
                 nest_test(fits$food_specific_linear, fits$food_specific_quadratic, "food_specific_curvature"))
  shape$p_holm_3 <- p.adjust(shape$p_raw, "holm")
  cont <- c("common_linear", "common_quadratic", "food_specific_linear", "food_specific_quadratic")
  lof <- do.call(rbind,lapply(cont,function(id) nest_test(fits[[id]], f, id)))
  lof$p_holm_4 <- p.adjust(lof$p_raw, "holm")
  rank <- model_comparison(fits)
  # Figure curves use the best supported model. For a categorical winner, only the five tested temperatures are estimable.
  selected <- rank$model[1]
  model <- fits[[selected]]
  grid <- new_grid(if (selected == "categorical") temperatures else seq(15,31,by=.1))
  pred <- cbind(model=selected,grid[c("temperature_c","food_portions_day")],linear_summary(model,design_new(model,grid)))
  equation <- equation_table(fits)
  equation <- equation[equation$model == selected, ]
  logged <- d
  logged$y <- log(logged$y)
  lf <- fit_models(logged)
  pairs <- means <- list()
  for (var in c("temp","food")) {
    marginal <- marginals(f, var)
    means[[var]] <- cbind(method = "OLS", marginal$table)
    pairs[[var]] <- cbind(factor = var, method = "OLS", pairwise_table(f, marginal))
  }
  cell <- aggregate(y ~ temperature_c+food_portions_day, d, function(v) c(n=length(v), mean=mean(v), sd=sd(v)))
  cell <- data.frame(cell[1:2],cell$y)
  diagnostics <- do.call(rbind,lapply(names(fits),function(id) {
    m <- fits[[id]]
    data.frame(model=id,unit_id=d$unit_id,fitted=fitted(m),residual=residuals(m),
               standardized_residual=rstandard(m),leverage=hatvalues(m),cooks_D=cooks.distance(m))
  }))
  list(diagnostics=diagnostics,counts=data.frame(n=nrow(d),missing=paste(setdiff(endpoint$unit_id,d$unit_id),collapse=", ")),
       primary=factor_tests(fits),log_sensitivity=factor_tests(lf),additive=additive,
       model_rank=rank,model_shape=shape,lack_of_fit=lof,equations=equation,predictions=pred,
       marginal_means=do.call(rbind,means),pairwise=do.call(rbind,pairs),treatment_cells=cell)
}
results <- lapply(columns,one_outcome)
collect <- function(field) do.call(rbind,lapply(names(results),function(id) cbind(outcome=id,results[[id]][[field]])))
for (field in names(results[[1]])) {
  z <- collect(field)
  if (field %in% c("primary","log_sensitivity","additive")) {
    family <- ifelse(z$outcome == "tissue","tissue","protein_energy")
    z$p_holm_family <- ave(z$p_raw, family, FUN = function(p) p.adjust(p, "holm"))
  }
  save_result(z,field)
}
# CHN records identified these cups by tube ID (701, 703, 719, 726 and 707, respectively).
# Repeat the composition tests with these five cups omitted only in the sensitivity analysis.
flagged_cups <- c("D3", "G1", "M2", "P2", "T4")
stopifnot(all(flagged_cups %in% endpoint$unit_id))
composition_sensitivity <- function(data, scenario) {
  summaries <- list()
  tests <- list()
  for (outcome in c("protein", "energy")) {
    d <- make_data(columns[[outcome]], data)
    fits <- fit_models(d)
    tests[[outcome]] <- factor_tests(fits)
    means <- marginals(fits$categorical, "temp")
    pairs <- pairwise_table(fits$categorical, means)
    start <- means$table$estimate[means$table$level == "15"]
    end <- means$table$estimate[means$table$level == "31"]
    cups_27c_one_portion <- sort(d$unit_id[d$temperature_c == 27 & d$food_portions_day == 1])
    summaries[[outcome]] <- data.frame(
      scenario = scenario, outcome = outcome, n = nrow(d),
      mean_15 = start, mean_31 = end, percent_change = 100 * (end / start - 1),
      p_contrast_holm10 = pairs$p_holm[pairs$contrast == "15 minus 31"],
      n_27c_one_portion = length(cups_27c_one_portion),
      cups_27c_one_portion = paste(cups_27c_one_portion, collapse = ", "))
  }
  combined <- do.call(rbind, tests)
  combined$p_joint <- p.adjust(combined$p_raw, "holm")
  result <- do.call(rbind, summaries)
  result$p_temperature_holm6 <- combined$p_joint[combined$test == "temperature_overall"]
  result
}
composition_checks <- rbind(composition_sensitivity(endpoint, "Primary"),
                            composition_sensitivity(endpoint[!endpoint$unit_id %in% flagged_cups, ], "Five cups excluded"))
save_result(composition_checks, "Table_S2")

# Pooled and 20-cell common-slope associations. Holm covers the two tests per response and denominator.
associations <- list()
for (basis in c("oxygen_umol_min_g_wet","oxygen_per_mussel","oxygen_per_est_g_dry")) {
  for (id in names(columns)) {
    d <- make_data(columns[[id]])
    d$o2 <- d[[basis]]
    z <- d[is.finite(d$o2),]
    models <- list(pooled=lm(y~o2,z), within_cell=lm(y~cell+o2,z))
    rs <- c(cor(z$y,z$o2),cor(resid(lm(y~cell,z)),resid(lm(o2~cell,z))))
    estimates <- do.call(rbind, lapply(models, function(m) {
      L <- matrix(as.numeric(names(coef(m)) == "o2"), nrow = 1)
      linear_summary(m, L)
    }))
    v <- data.frame(outcome = id, denominator = basis, method = "OLS",
                    analysis = names(models), n = nrow(z), r = rs, estimates)
    v$p_holm_2 <- p.adjust(v$p_raw, "holm")
    associations[[length(associations) + 1L]] <- v
  }
}
save_result(do.call(rbind,associations),"associations")
baseline_fields <- c("unit_id","stage","thermal_range","temperature_c","food_portions_day","tissue_index_g_g")
e <- transform(endpoint,stage="endpoint",thermal_range=ifelse(temperature_c<=23,"cool_15_23","warm_27_31"))
baseline$stage <- "T0"
bdata <- rbind(e[baseline_fields],baseline[baseline_fields])
baseline_fit <- analyse(bdata)
save_result(baseline_fit$groups,"baseline_means")
save_result(baseline_fit$results,"Table_4")
save_result(bdata[is.finite(bdata$tissue_index_g_g),],"baseline_plot_data")
# Descriptive crossing in the pre-specified feeding-averaged common linear model.
tissue_fit <- fit_models(make_data(columns["tissue"]))$common_linear
intercept <- mean(predict(tissue_fit,new_grid(23)))
save_result(data.frame(temperature_c=23+(mean(baseline$tissue_index_g_g)-intercept)/coef(tissue_fit)[["x"]]),"baseline_crossing")
