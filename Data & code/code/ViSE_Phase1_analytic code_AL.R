library(mclust)
library(dplyr)
library(tidyr)
library(ggplot2)
library(lme4)
library(lmerTest)

set.seed(1205)


# 0. Setup ------------------------------------------------------------------

# The folder that holds "analyzable data" and "code". "." means the working
# directory: call setwd() on that folder first, or write its path here.

base_dir <- "."

data_dir <- file.path(base_dir, "analyzable data")
out_dir  <- file.path(base_dir, "results")
dir.create(file.path(out_dir, "tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
date_tag <- "12.24.2026"
table_file  <- function(name) file.path(out_dir, "tables", paste0("ViSE_Phase1_manuscript_", name, "_", date_tag, "_AL.csv"))
figure_file <- function(name) file.path(out_dir, "figures", paste0("ViSE_Phase1_manuscript_", name, "_", date_tag, "_AL.png"))

sink(file.path(out_dir, paste0("ViSE_Phase1_Manuscript_Results_Log_", date_tag, "_AL.txt")), split = TRUE)

participant <- read.csv(file.path(data_dir, "ViSE_Phase1_preprocessed_Participant_12.6.2026_AL.csv"))
task1       <- read.csv(file.path(data_dir, "ViSE_Phase1_preprocessed_Task1_Pictures_12.6.2026_AL.csv"))
task2       <- read.csv(file.path(data_dir, "ViSE_Phase1_preprocessed_Task2_Pairs_12.6.2026_AL.csv"))
cat("[read] participant:", dim(participant), "\n")   # 682 x 28, all recruited participants
cat("[read] task 1:", dim(task1), "\n")              # 31080 x 19, analyzed participants only
cat("[read] task 2:", dim(task2), "\n")              # 18660 x 19, analyzed participants only
colSums(is.na(task1[, c("negativity", "arousal", "controllability", "reappraisal", "ambiguity", "disengagement", "authenticity")]))   # all 0
colSums(is.na(task2[, c("loc_correct", "negativity_change", "arousal_change")]))                                                     # all 0

# 0.1 Criteria --------------------------------------------------------------
alpha              <- .05
bf_difference      <- 3       # BF10 above 3 = evidence for a difference
bf_none            <- 1 / 3   # BF10 below 1/3 = evidence for no difference
bf_prior_scale     <- sqrt(2) / 2   # scale of the JZS Bayes factor
sign_threshold     <- .75     # midpoint between chance (.50) and 1
loc_threshold      <- .625    # midpoint between chance (.25) and 1
authenticity_floor <- 5       # midpoint of the 1 to 9 scale

# 0.2 Helper: print a result and keep it ------------------------------------
reported <- data.frame()
report <- function(section, text) {
  cat("   >>", text, "\n")
  reported <<- rbind(reported, data.frame(section = section, text = text))
}

# 0.3 Helper: one coefficient of a mixed model as text ----------------------
# Estimate, SE, 95% CI, and p value (lmerTest).
b_text <- function(model, term) {
  row <- coef(summary(model))[term, ]
  b <- row[["Estimate"]]; se <- row[["Std. Error"]]; p <- row[["Pr(>|t|)"]]
  sprintf("b = %.2f, SE = %.2f, 95%% CI [%.2f, %.2f], p %s", b, se, b - qnorm(.975) * se, b + qnorm(.975) * se,
          ifelse(p < .001, "< .001", sub("0\\.", ".", sprintf("= %.3f", p))))
}

# 0.4 Helper: high minus low of a triplet model as text ---------------------
# The sum of the two step coefficients; SE from their covariance matrix.
low_high_text <- function(model) {
  weights <- c(0, 1, 1)                                     # intercept, low to moderate, moderate to high
  b  <- sum(weights * fixef(model))
  se <- sqrt(as.numeric(t(weights) %*% as.matrix(vcov(model)) %*% weights))
  p  <- lmerTest::contest(model, L = weights, joint = FALSE)[["Pr(>|t|)"]]
  sprintf("b = %.2f, SE = %.2f, 95%% CI [%.2f, %.2f], p %s", b, se, b - qnorm(.975) * se, b + qnorm(.975) * se,
          ifelse(p < .001, "< .001", sub("0\\.", ".", sprintf("= %.3f", p))))
}

# 0.5 Helper: Bayes factor of a t test --------------------------------------
# JZS Bayes factor (Rouder et al., 2009): a difference against no difference.
#   n_eff = n for one group; n1 * n2 / (n1 + n2) for two groups
#   df    = n - 1 for one group; n1 + n2 - 2 for two groups
jzs_bf10 <- function(t, n_eff, df) {
  integrand <- function(g) {
    (1 + n_eff * g * bf_prior_scale^2)^(-1 / 2) *
      (1 + t^2 / ((1 + n_eff * g * bf_prior_scale^2) * df))^(-(df + 1) / 2) *
      (2 * pi)^(-1 / 2) * g^(-3 / 2) * exp(-1 / (2 * g))
  }
  integrate(integrand, lower = 0, upper = Inf, rel.tol = 1e-10)$value / (1 + t^2 / df)^(-(df + 1) / 2)
}
jzs_bf10(t = 2.03, n_eff = 80, df = 79)                     # 0.86

# 0.6 Helper: two versions of a scene, rated by different participants ------
# Welch's t test and Hedges's g with its 95% CI.
compare_two <- function(x, y) {
  welch   <- t.test(x, y)
  student <- t.test(x, y, var.equal = TRUE)
  g       <- effectsize::hedges_g(x, y)
  data.frame(n_1 = length(x), n_2 = length(y), diff = mean(x) - mean(y),
             t = unname(welch$statistic), df = unname(welch$parameter), p = welch$p.value,
             g = g$Hedges_g, g_ci_low = g$CI_low, g_ci_high = g$CI_high,
             t_student = unname(student$statistic))
}

# 0.7 Look of the figures ---------------------------------------------------
theme_set(theme_classic(base_size = 11) +
            theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                  legend.position = "bottom"))
type_colors   <- c("Low" = "#F4A582", "Moderate" = "#D6402B", "High" = "#67001F", "Origin" = "#A9C0D6", "Variant" = "#4F7397")
# The same colors, 35% darker, for the outlines of the dots
rgb_dark      <- grDevices::col2rgb(type_colors) * 0.65
type_outlines <- setNames(grDevices::rgb(rgb_dark[1, ], rgb_dark[2, ], rgb_dark[3, ], maxColorValue = 255), names(type_colors))
figure_red    <- "#67001F"


# 1. Method -----------------------------------------------------------------

# 1.1 Creating the ViSE Library ---------------------------------------------
scenes <- task1 %>% dplyr::distinct(set_id, category, cue_quadrant)
cat("[distinct] scenes:", dim(scenes), "\n")                # 200 x 3
length(unique(task1$stimulus_id)); length(unique(task2$pair_id))   # 500 images, 300 pairs

category_n <- table(scenes$category)
category_n                                                  # Environmental 31, Filler 100, Injury 25, Objects 21, Social 23
report("Creating the ViSE Library",
       sprintf("(environmental threats: %d; injury: %d; social situations: %d; objects: %d) and %d filler pairs",
               category_n["Environmental"], category_n["Injury"], category_n["Social"], category_n["Objects"], category_n["Filler"]))

quadrant_n <- table(scenes$category == "Filler", scenes$cue_quadrant)
quadrant_n                                                  # triplets: BL 31, BR 34, TL 13, TR 22; filler pairs: BL 27, BR 49, TL 7, TR 17
report("Creating the ViSE Library",
       sprintf("the top left in %d, the top right in %d, the bottom left in %d, and the bottom right in %d; in the filler pairs",
               quadrant_n["FALSE", "TL"], quadrant_n["FALSE", "TR"], quadrant_n["FALSE", "BL"], quadrant_n["FALSE", "BR"]))
report("Creating the ViSE Library",
       sprintf("it was the top left in %d, the top right in %d, the bottom left in %d, and the bottom right in %d",
               quadrant_n["TRUE", "TL"], quadrant_n["TRUE", "TR"], quadrant_n["TRUE", "BL"], quadrant_n["TRUE", "BR"]))

# 1.2 Procedure: allocation to the 10 groups --------------------------------
group_images <- task1 %>% dplyr::distinct(block, trial, stimulus_id, set_id, image_type, category, cue_quadrant) %>% dplyr::arrange(block, trial)
group_pairs  <- task2 %>% dplyr::distinct(block, trial, pair_id, set_id, pair_type, category, cue_quadrant) %>% dplyr::arrange(block, trial)
cat("[distinct] images by group:", dim(group_images), "\n") # 500 x 7: every image is in exactly one group
cat("[distinct] pairs by group:", dim(group_pairs), "\n")   # 300 x 7: every pair is in exactly one group
table(group_images$block, group_images$image_type)          # 10 of each version per group
table(group_pairs$block, group_pairs$pair_type)             # 10 of each pair type per group
# Scenes that a group saw twice (within or between the tasks): none
sum(duplicated(rbind(group_images[, c("block", "set_id")], group_pairs[, c("block", "set_id")])))   # 0
# Longest run of the same content category
max(tapply(group_images$category, group_images$block, function(x) max(rle(x)$lengths)))       # 3
max(tapply(group_pairs$category, group_pairs$block, function(x) max(rle(x)$lengths)))         # 3

# 1.3 Procedure: duration ---------------------------------------------------
# Analyzed participants; from consent to the last demographic question.
analyzed <- participant %>% dplyr::filter(excluded == 0)
cat("[filter] analyzed participants:", dim(analyzed), "\n") # 622 x 28
report("Procedure", sprintf("a median of %.0f min (interquartile range = %.0f to %.0f min)", median(analyzed$session_min),
                            quantile(analyzed$session_min, .25), quantile(analyzed$session_min, .75)))

# 1.4 Participants ----------------------------------------------------------
report("Participants", sprintf("We recruited %d participants through Prolific", nrow(participant)))
gender_n <- table(analyzed$gender)
gender_n                                                    # man 307, non-binary 3, prefer not to answer 4, woman 308
report("Participants", sprintf("%d participants: %d women (%.2f%%), %d men (%.2f%%), and %d nonbinary participants (%.2f%%)", nrow(analyzed),
                               gender_n["woman"], 100 * gender_n["woman"] / nrow(analyzed),
                               gender_n["man"], 100 * gender_n["man"] / nrow(analyzed),
                               gender_n["non-binary"], 100 * gender_n["non-binary"] / nrow(analyzed)))
report("Participants", sprintf("Age ranged from %d to %d years (M = %.2f, SD = %.2f)", min(analyzed$age, na.rm = TRUE),
                               max(analyzed$age, na.rm = TRUE), mean(analyzed$age, na.rm = TRUE), sd(analyzed$age, na.rm = TRUE)))
race_n <- colSums(analyzed[, c("race_white", "race_black", "race_asian", "race_mixed", "race_other",
                               "race_american_indian_alaska_native", "race_native_hawaiian_pacific_islander")] == 1)
race_n                                                      # 194 179 157 55 46 1 1
race_pct <- 100 * race_n / nrow(analyzed)
report("Participants", sprintf("%d (%.2f%%) selected White, %d (%.2f%%) Black or African American, %d (%.2f%%) Asian, %d (%.2f%%) mixed, %d (%.2f%%) other",
                               race_n[1], race_pct[1], race_n[2], race_pct[2], race_n[3], race_pct[3], race_n[4], race_pct[4], race_n[5], race_pct[5]))
report("Participants", sprintf("%d (%.2f%%) American Indian or Alaska Native, and %d (%.2f%%) Native Hawaiian or Other Pacific Islander",
                               race_n[6], race_pct[6], race_n[7], race_pct[7]))
report("Participants", sprintf("was reported by %.2f%% of participants", 100 * mean(analyzed$hispanic == "yes")))
report("Participants", sprintf("a bachelor’s degree (%.2f%%) or a graduate or professional degree (%.2f%%)",
                               100 * mean(grepl("bachelor", analyzed$education)), 100 * mean(grepl("graduate", analyzed$education))))

# 1.5 Participants: sample size ---------------------------------------------
report("Participants", sprintf("each group was completed by %d to %d participants", min(table(analyzed$block)), max(table(analyzed$block))))
range(table(task1$stimulus_id)); range(table(task2$pair_id))   # 57 68 raters per image; 58 68 per pair
report("Participants", sprintf("an effect size difference of %.2f with power of .80", power.t.test(n = 60, power = .80)$delta))   # two-sided, alpha = .05
ceiling(60 * 10 / (1 - .12))                                # 682 = 600 participants plus 12% exclusions

# 1.6 Participants: exclusions ----------------------------------------------
report("Participants", sprintf("%d participants failed both checks and %d reported answering at random, resulting in a total exclusion of %d participants",
                               sum(participant$excl_failed_both_checks), sum(participant$excl_answered_at_random), sum(participant$excluded)))
sum(participant$excl_session_under_15_min)                  # 0 sessions under 15 minutes


# 2. Descriptive Statistics -------------------------------------------------

rating_names  <- c("negativity", "arousal", "controllability", "reappraisal", "ambiguity", "disengagement", "authenticity")
rating_labels <- c("Negativity", "Arousal", "Controllability", "Reappraisal Affordance", "Ambiguity", "Motivation to Disengage", "Authenticity")
type_names    <- c("neutral", "moderate", "high", "origin", "variant")
type_labels   <- c("Low", "Moderate", "High", "Origin", "Variant")

# 2.1 Mean of every image on the seven ratings ------------------------------
# Unit of analysis: image (500), each rated by 57 to 68 participants.
image_means <- task1 %>%
  dplyr::group_by(stimulus_id, set_id, image_type, category) %>%
  dplyr::summarise(dplyr::across(dplyr::all_of(rating_names), mean), .groups = "drop") %>%
  dplyr::mutate(image_type = factor(image_type, levels = type_names, labels = type_labels),
                set_type   = factor(ifelse(category == "Filler", "Filler Pairs", "Triplets"), levels = c("Triplets", "Filler Pairs")))
cat("[summarise] image means:", dim(image_means), "\n")     # 500 x 12

image_means_long <- image_means %>%
  tidyr::pivot_longer(cols = dplyr::all_of(rating_names), names_to = "rating", values_to = "mean") %>%
  dplyr::mutate(rating = factor(rating, levels = rating_names, labels = rating_labels))
cat("[reshape] image means, one row per rating:", dim(image_means_long), "\n")   # 3500 x 7

# Mean, SD, and 95% CI (t distribution) of every image on every rating
image_norms <- task1 %>%
  tidyr::pivot_longer(cols = dplyr::all_of(rating_names), names_to = "rating", values_to = "value") %>%
  dplyr::group_by(stimulus_id, image_type, rating) %>%
  dplyr::summarise(n = dplyr::n(), mean = mean(value), sd = sd(value), .groups = "drop") %>%
  dplyr::mutate(ci_low = mean - qt(.975, n - 1) * sd / sqrt(n), ci_high = mean + qt(.975, n - 1) * sd / sqrt(n))
cat("[summarise] image norms:", dim(image_norms), "\n")     # 3500 x 8

# 2.2 Reliability of the image means (split halves) -------------------------
# The raters of each group are split at random into two halves, 500 times;
# the 500 image means of the two halves are correlated; the mean correlation is
# corrected with the Spearman-Brown formula.
n_splits      <- 500
subject_ids   <- unique(task1$Sub_ID)
subject_block <- task1$block[match(subject_ids, task1$Sub_ID)]
split_r <- matrix(NA, nrow = n_splits, ncol = length(rating_names), dimnames = list(NULL, rating_names))
for (i in seq_len(n_splits)) {
  half     <- ave(seq_along(subject_ids), subject_block, FUN = function(x) sample(rep(1:2, length.out = length(x))))
  row_half <- half[match(task1$Sub_ID, subject_ids)]
  for (r in rating_names) {
    half_means    <- tapply(task1[[r]], list(task1$stimulus_id, row_half), mean)
    split_r[i, r] <- cor(half_means[, 1], half_means[, 2])
  }
}
reliability <- 2 * colMeans(split_r) / (1 + colMeans(split_r))
round(reliability, 2)                                       # .98 .91 .83 .88 .89 .95 .87
report("Descriptive Statistics", sub("0\\.", ".", sub("0\\.", ".", sprintf("ranged from %.2f to %.2f", min(reliability), max(reliability)))))

# 2.3 Mean and SD of each version ------------------------------------------
# Table 2, M (SD) of the 100 image means of each version
table2_means <- image_means_long %>%
  dplyr::group_by(rating, image_type) %>%
  dplyr::summarise(n_images = dplyr::n(), m = mean(mean), sd = sd(mean), .groups = "drop")
print(as.data.frame(table2_means), digits = 3)
negativity_text <- table2_means %>% dplyr::filter(rating == "Negativity") %>%
  dplyr::mutate(text = sprintf("(M = %.2f, SD = %.2f)", m, sd)) %>% dplyr::pull(text)
report("Descriptive Statistics", paste("mean negativity rose from the low versions", negativity_text[1], "through the moderate versions",
                                       negativity_text[2], "to the high versions", negativity_text[3]))
report("Descriptive Statistics", paste("The filler origins", negativity_text[4], "and variants", negativity_text[5]))

# 2.4 Correlations between the image means ----------------------------------
rating_r <- cor(image_means[, rating_names])
round(rating_r, 2)
rating_p <- sapply(rating_names, function(a) sapply(rating_names, function(b) cor.test(image_means[[a]], image_means[[b]])$p.value))
round(rating_p, 3)                                          # Table 2: bold = p < .05
is_triplet <- image_means$set_type == "Triplets"
r_all      <- rating_r["negativity", "arousal"]                                            # .75
r_triplets <- cor(image_means$negativity[is_triplet],  image_means$arousal[is_triplet])    # .80
r_fillers  <- cor(image_means$negativity[!is_triplet], image_means$arousal[!is_triplet])   # .64
report("Descriptive Statistics", gsub("0\\.", ".", sprintf("(r = %.2f; triplet images: r = %.2f; filler images: r = %.2f", r_all, r_triplets, r_fillers)))
report("Descriptive Statistics", gsub("0\\.", ".", sprintf("rated as more negative (r = %.2f)", rating_r["negativity", "authenticity"])))

# Table 2 as printed
table2 <- table2_means %>%
  dplyr::mutate(cell = sprintf("%.2f (%.2f)", m, sd)) %>%
  dplyr::select(rating, image_type, cell) %>%
  tidyr::pivot_wider(names_from = image_type, values_from = cell) %>%
  dplyr::mutate(Reliability = sub("0\\.", ".", sprintf("%.2f", reliability)))
for (j in 1:6) {
  cell  <- sub("0\\.", ".", sprintf("%.2f", rating_r[, j]))
  cell  <- sub("-.00", ".00", cell, fixed = TRUE)                       
  cell  <- ifelse(rating_p[, j] < alpha, paste0(cell, "*"), cell)        # * = bold in the manuscript
  table2[[as.character(j)]] <- ifelse(1:7 == j, "-", ifelse(1:7 < j, "", cell))
}
print(as.data.frame(table2))

# 2.5 Exploratory affect clusters -------------------------------------------
# Gaussian mixture model of the 500 pairs of image means (negativity, arousal).
# The BIC compares models with one to eight clusters; the bootstrap likelihood
# ratio test (500 samples) tests the number of clusters.
affect_matrix  <- as.matrix(image_means[, c("negativity", "arousal")])
affect_mixture <- Mclust(affect_matrix, G = 1:8, verbose = FALSE)
summary(affect_mixture)                                     # EEV, 4 components, BIC = -2941.60
cluster_test <- mclustBootstrapLRT(affect_matrix, modelName = affect_mixture$modelName, maxG = 5, nboot = 500, verbose = FALSE)
cluster_test                                                # 3 vs. 4: p = .002; 4 vs. 5: p = .491
report("Descriptive Statistics", gsub("0\\.", ".", sprintf("favored four over three clusters (p = %.3f) but not five over four (p = %.3f)",
                                                           cluster_test$p.value[3], cluster_test$p.value[4])))

# Clusters numbered from the lowest to the highest center
cluster_order  <- order(colSums(affect_mixture$parameters$mean))
cluster_labels <- c("Low negativity, low arousal", "Moderate negativity, low arousal", "Moderate negativity, high arousal", "High negativity, high arousal")
image_means$cluster <- match(affect_mixture$classification, cluster_order)
cluster_summary <- image_means %>%
  dplyr::group_by(cluster) %>%
  dplyr::summarise(n = dplyr::n(), negativity_m = mean(negativity), negativity_sd = sd(negativity),
                   arousal_m = mean(arousal), arousal_sd = sd(arousal), .groups = "drop")
print(as.data.frame(cluster_summary), digits = 3)
report("Descriptive Statistics", sprintf("n = %d; negativity: M = %.2f; arousal: M = %.2f)", cluster_summary$n[1], cluster_summary$negativity_m[1], cluster_summary$arousal_m[1]))
report("Descriptive Statistics", sprintf("n = %d; M = %.2f and %.2f), moderate negativity and high arousal", cluster_summary$n[2], cluster_summary$negativity_m[2], cluster_summary$arousal_m[2]))
report("Descriptive Statistics", sprintf("n = %d; M = %.2f and %.2f), and high negativity", cluster_summary$n[3], cluster_summary$negativity_m[3], cluster_summary$arousal_m[3]))
report("Descriptive Statistics", sprintf("n = %d; M = %.2f and %.2f). Cluster membership", cluster_summary$n[4], cluster_summary$negativity_m[4], cluster_summary$arousal_m[4]))

# Cluster membership by image type (unit of analysis: image)
cluster_by_type <- table(image_means$image_type, image_means$cluster)
cluster_by_type
type_test <- chisq.test(cluster_by_type)
type_test                                                 
min(type_test$expected)
report("Descriptive Statistics", sprintf("χ2(%d, N = %d) = %.2f, p < .001", type_test$parameter, sum(cluster_by_type), type_test$statistic))
type_test$p.value < .001                                    # TRUE
filler_cluster_test <- fisher.test(cluster_by_type[c("Origin", "Variant"), ])
report("Descriptive Statistics", sub("0\\.", ".", sprintf("across the clusters (p = %.3f)", filler_cluster_test$p.value)))

# Cluster membership by content category (300 triplet images; Table S1)
triplet_images      <- image_means %>% dplyr::filter(set_type == "Triplets")
cat("[filter] triplet images:", dim(triplet_images), "\n")  # 300 x 13
cluster_by_category <- table(triplet_images$category, triplet_images$cluster)
cluster_by_category

# 2.6 Figure 2 --------------------------------------------------------------
region_step <- 0.01
region_grid <- expand.grid(negativity = round(seq(-1, 11, by = region_step), 2), arousal = round(seq(-1, 11, by = region_step), 2))
region_grid$density <- dens(data = as.matrix(region_grid), modelName = affect_mixture$modelName, parameters = affect_mixture$parameters)
density_sorted <- sort(region_grid$density, decreasing = TRUE)
region_cutoff  <- density_sorted[which(cumsum(density_sorted) * region_step^2 >= .99)[1]]
region_grid    <- region_grid %>% dplyr::filter(negativity > 1, negativity < 9, arousal > 1, arousal < 9)
cat("[filter] grid within the rating scale:", dim(region_grid), "\n")   # 638401 x 3
region_grid$cluster <- match(predict(affect_mixture, newdata = as.matrix(region_grid[, c("negativity", "arousal")]))$classification, cluster_order)
cluster_regions <- region_grid %>% dplyr::filter(density >= region_cutoff)
cluster_centers <- as.data.frame(t(affect_mixture$parameters$mean)[cluster_order, ])
cluster_numbers <- data.frame(negativity = c(1.5, 5.6, 3.6, 8.6), arousal = c(5.4, 1.9, 7.1, 3.4), label = 1:4)
panel_r <- data.frame(set_type = factor(c("Triplets", "Filler Pairs"), levels = c("Triplets", "Filler Pairs")),
                      label = sprintf("italic(r) == '%s'", sub("0\\.", ".", sprintf("%.2f", c(r_triplets, r_fillers)))))

figure2 <- ggplot(image_means, aes(x = negativity, y = arousal, fill = image_type, color = image_type)) +
  geom_raster(data = cluster_regions, aes(x = negativity, y = arousal, alpha = factor(cluster)), inherit.aes = FALSE, fill = "grey30", show.legend = FALSE) +
  scale_alpha_manual(values = c("1" = 0.07, "2" = 0.17, "3" = 0.11, "4" = 0.25)) +
  geom_contour(data = region_grid, aes(x = negativity, y = arousal, z = cluster), inherit.aes = FALSE, breaks = c(1.5, 2.5, 3.5), color = "white", linewidth = 0.5) +
  geom_point(shape = 21, stroke = 0.45, size = 1.6, alpha = 0.9) +
  geom_point(data = cluster_centers, aes(x = negativity, y = arousal), inherit.aes = FALSE, shape = 3, size = 3.2, stroke = 1.7, color = "white") +
  geom_point(data = cluster_centers, aes(x = negativity, y = arousal), inherit.aes = FALSE, shape = 3, size = 3, stroke = 0.9, color = "black") +
  geom_text(data = cluster_numbers, aes(x = negativity, y = arousal, label = label), inherit.aes = FALSE, size = 4, fontface = "bold", color = "grey25") +
  geom_text(data = panel_r, aes(x = 1.2, y = 8.6, label = label), inherit.aes = FALSE, hjust = 0, size = 3.6, parse = TRUE) +
  facet_wrap(~ set_type, nrow = 1) +
  scale_fill_manual(values = type_colors) +
  scale_color_manual(values = type_outlines) +
  scale_x_continuous(limits = c(1, 9), breaks = seq(1, 9, 2)) +
  scale_y_continuous(limits = c(1, 9), breaks = seq(1, 9, 2)) +
  coord_equal() +
  guides(fill = guide_legend(override.aes = list(size = 2.6))) +
  labs(x = "Mean Negativity (1 to 9)", y = "Mean Arousal (1 to 9)", fill = NULL, color = NULL)
ggsave(figure_file("Figure2"), figure2, width = 8, height = 4.6, dpi = 300)


# 3. Between-Person Ratings -------------------------------------------------

# 3.1 Across triplets: linear mixed models ----------------------------------
# rating ~ two steps. Each coefficient is one step of the gradient:
#   step_moderate = moderate minus low; step_high = high minus moderate
# Random effects: intercept per participant (Sub_ID); intercept and both
# steps per scene (set_id, 100).
triplet_data <- task1 %>%
  dplyr::filter(!is.na(level)) %>%
  dplyr::mutate(step_moderate = as.integer(level >= 1), step_high = as.integer(level == 2))
cat("[filter] triplet ratings:", dim(triplet_data), "\n")   # 18646 x 21
length(unique(triplet_data$Sub_ID)); length(unique(triplet_data$set_id))   # 622, 100
bobyqa <- lmerControl(optimizer = "bobyqa")

# 3.1.1 Negativity
negativity_model <- lmer(negativity ~ step_moderate + step_high + (1 | Sub_ID) + (1 + step_moderate + step_high | set_id),
                         data = triplet_data, control = bobyqa)
summary(negativity_model)
isSingular(negativity_model); negativity_model@optinfo$conv$lme4$messages   # FALSE, NULL = converged, no boundary estimate
report("Between-Person Ratings", paste0("than the low versions (", b_text(negativity_model, "step_moderate")))
report("Between-Person Ratings", paste0("than the moderate versions (", b_text(negativity_model, "step_high")))
report("Between-Person Ratings", paste0("negativity significantly increased (", low_high_text(negativity_model)))
# “The size of both steps varied across specific triplets”: SD of the random steps
as.data.frame(VarCorr(negativity_model))[, c("grp", "var1", "var2", "sdcor")]   # SD of the steps: 1.51 (low to moderate), 1.03 (moderate to high)

# 3.1.2 Arousal
arousal_model <- lmer(arousal ~ step_moderate + step_high + (1 | Sub_ID) + (1 + step_moderate + step_high | set_id), data = triplet_data, control = bobyqa)
isSingular(arousal_model)                                   # FALSE

# 3.1.3 Controllability
controllability_model <- lmer(controllability ~ step_moderate + step_high + (1 | Sub_ID) + (1 + step_moderate + step_high | set_id), data = triplet_data, control = bobyqa)
isSingular(controllability_model)                           # FALSE

# 3.1.4 Reappraisal affordance
reappraisal_model <- lmer(reappraisal ~ step_moderate + step_high + (1 | Sub_ID) + (1 + step_moderate + step_high | set_id), data = triplet_data, control = bobyqa)
isSingular(reappraisal_model)                               # FALSE

# 3.1.5 Ambiguity
ambiguity_model <- lmer(ambiguity ~ step_moderate + step_high + (1 | Sub_ID) + (1 + step_moderate + step_high | set_id), data = triplet_data, control = bobyqa)
isSingular(ambiguity_model)                                 # FALSE

# 3.1.6 Motivation to disengage
disengagement_model <- lmer(disengagement ~ step_moderate + step_high + (1 | Sub_ID) + (1 + step_moderate + step_high | set_id), data = triplet_data, control = bobyqa)
isSingular(disengagement_model)                             # FALSE

# 3.1.7 Authenticity (Figure 3)
authenticity_model <- lmer(authenticity ~ step_moderate + step_high + (1 | Sub_ID) + (1 + step_moderate + step_high | set_id), data = triplet_data, control = bobyqa)
isSingular(authenticity_model)                              # FALSE
b_text(authenticity_model, "step_moderate")                 # b = -0.30, p < .001
b_text(authenticity_model, "step_high")                     # b = -0.32, p < .001
low_high_text(authenticity_model)                           # b = -0.62, p < .001

# 3.1.8 The other ratings in the order of the text
# From the low to the moderate version
report("Between-Person Ratings", paste0("that increased were arousal (", b_text(arousal_model, "step_moderate")))
report("Between-Person Ratings", paste0("controllability (", b_text(controllability_model, "step_moderate")))
report("Between-Person Ratings", paste0("reappraisal affordance (", b_text(reappraisal_model, "step_moderate")))
report("Between-Person Ratings", paste0("ambiguity (", b_text(ambiguity_model, "step_moderate")))
report("Between-Person Ratings", paste0("and the motivation to disengage (", b_text(disengagement_model, "step_moderate")))
# From the moderate to the high version
report("Between-Person Ratings", paste0("that increased further were arousal (", b_text(arousal_model, "step_high")))
report("Between-Person Ratings", paste0("and the motivation to disengage (", b_text(disengagement_model, "step_high")))
report("Between-Person Ratings", paste0("that decreased were reappraisal affordance (", b_text(reappraisal_model, "step_high")))
report("Between-Person Ratings", paste0("and ambiguity (", b_text(ambiguity_model, "step_high")))
report("Between-Person Ratings", paste0("Controllability (", b_text(controllability_model, "step_high"), ") did not change"))
# From the low to the high version (sum of the two steps)
report("Between-Person Ratings", paste0("From the low to the high version, arousal (", low_high_text(arousal_model)))
report("Between-Person Ratings", paste0("controllability (", low_high_text(controllability_model)))
report("Between-Person Ratings", paste0("and the motivation to disengage (", low_high_text(disengagement_model), ") were higher"))
report("Between-Person Ratings", paste0("whereas reappraisal affordance (", low_high_text(reappraisal_model)))
report("Between-Person Ratings", paste0("and ambiguity (", low_high_text(ambiguity_model), ") did not differ"))

# 3.2 Across filler pairs: linear mixed models ------------------------------
# rating ~ variant (variant minus origin); random intercept per participant,
# random intercept and variant effect per scene.
filler_data <- task1 %>% dplyr::filter(category == "Filler") %>% dplyr::mutate(variant = as.integer(image_type == "variant"))
cat("[filter] filler ratings:", dim(filler_data), "\n")     # 12434 x 20
length(unique(filler_data$Sub_ID)); length(unique(filler_data$set_id))   # 622, 100
filler_negativity_model      <- lmer(negativity      ~ variant + (1 | Sub_ID) + (1 + variant | set_id), data = filler_data, control = bobyqa)
filler_arousal_model         <- lmer(arousal         ~ variant + (1 | Sub_ID) + (1 + variant | set_id), data = filler_data, control = bobyqa)
filler_controllability_model <- lmer(controllability ~ variant + (1 | Sub_ID) + (1 + variant | set_id), data = filler_data, control = bobyqa)
filler_reappraisal_model     <- lmer(reappraisal     ~ variant + (1 | Sub_ID) + (1 + variant | set_id), data = filler_data, control = bobyqa)
filler_ambiguity_model       <- lmer(ambiguity       ~ variant + (1 | Sub_ID) + (1 + variant | set_id), data = filler_data, control = bobyqa)
filler_disengagement_model   <- lmer(disengagement   ~ variant + (1 | Sub_ID) + (1 + variant | set_id), data = filler_data, control = bobyqa)
filler_authenticity_model    <- lmer(authenticity    ~ variant + (1 | Sub_ID) + (1 + variant | set_id), data = filler_data, control = bobyqa)
report("Between-Person Ratings", paste0("less negative than the origins (", b_text(filler_negativity_model, "variant")))
report("Between-Person Ratings", paste0("lower motivation to disengage (", b_text(filler_disengagement_model, "variant")))

# “The other ratings did not differ between origin and variant”
b_text(filler_arousal_model, "variant")                     # p = .059
b_text(filler_controllability_model, "variant")             # p = .451
b_text(filler_reappraisal_model, "variant")                 # p = .726
b_text(filler_ambiguity_model, "variant")                   # p = .805
b_text(filler_authenticity_model, "variant")                # p = .135

# 3.3 Figure 3 --------------------------------------------------------------
step_p <- rbind(
  data.frame(rating = rating_labels[1], step = 1:3, p = c(coef(summary(negativity_model))[2:3, 5],      coef(summary(filler_negativity_model))[2, 5])),
  data.frame(rating = rating_labels[2], step = 1:3, p = c(coef(summary(arousal_model))[2:3, 5],         coef(summary(filler_arousal_model))[2, 5])),
  data.frame(rating = rating_labels[3], step = 1:3, p = c(coef(summary(controllability_model))[2:3, 5], coef(summary(filler_controllability_model))[2, 5])),
  data.frame(rating = rating_labels[4], step = 1:3, p = c(coef(summary(reappraisal_model))[2:3, 5],     coef(summary(filler_reappraisal_model))[2, 5])),
  data.frame(rating = rating_labels[5], step = 1:3, p = c(coef(summary(ambiguity_model))[2:3, 5],       coef(summary(filler_ambiguity_model))[2, 5])),
  data.frame(rating = rating_labels[6], step = 1:3, p = c(coef(summary(disengagement_model))[2:3, 5],   coef(summary(filler_disengagement_model))[2, 5])),
  data.frame(rating = rating_labels[7], step = 1:3, p = c(coef(summary(authenticity_model))[2:3, 5],    coef(summary(filler_authenticity_model))[2, 5])))
step_marks <- step_p %>%
  dplyr::mutate(rating  = factor(rating, levels = rating_labels),
                label   = dplyr::case_when(p < .001 ~ "***", p < .01 ~ "**", p < .05 ~ "*", TRUE ~ "ns"),
                x_start = c(1, 2, 4)[step] + 0.07, x_end = x_start + 0.86)   # bracket between two neighboring versions
table(step_marks$rating, step_marks$label)

version_means <- image_means_long %>%
  dplyr::group_by(rating, set_type, image_type) %>%
  dplyr::summarise(mean = mean(mean), .groups = "drop")
cat("[summarise] mean of the image means:", dim(version_means), "\n")   # 35 x 4
figure3 <- ggplot(image_means_long, aes(x = image_type, y = mean, group = set_id)) +
  geom_line(color = "grey70", linewidth = 0.25, alpha = 0.6) +
  geom_line(data = version_means, aes(group = set_type), color = figure_red, linewidth = 0.9) +
  geom_point(data = version_means, aes(group = set_type), color = figure_red, size = 1.6) +
  geom_segment(data = step_marks, aes(x = x_start, xend = x_end, y = 9.05, yend = 9.05), inherit.aes = FALSE, linewidth = 0.35) +
  geom_text(data = dplyr::filter(step_marks, label != "ns"), aes(x = (x_start + x_end) / 2, y = 9.05, label = label), inherit.aes = FALSE, vjust = 0.25, size = 4) +
  geom_text(data = dplyr::filter(step_marks, label == "ns"), aes(x = (x_start + x_end) / 2, y = 9.05, label = label), inherit.aes = FALSE, vjust = -0.45, size = 3) +
  facet_wrap(~ rating, nrow = 2, axes = "all") +
  scale_y_continuous(limits = c(1, 9.6), breaks = seq(1, 9, 2)) +
  labs(x = NULL, y = "Image Mean (1 to 9)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(figure_file("Figure3"), figure3, width = 11, height = 6.2, dpi = 300)

# 3.4 Within triplets and filler pairs: Welch t, Hedges's g, BF10 -----------
triplet_ids <- sort(unique(triplet_data$set_id))
filler_ids  <- sort(unique(filler_data$set_id))
moderate_low_rows <- list(); high_moderate_rows <- list(); high_low_rows <- list(); variant_origin_rows <- list()
for (s in triplet_ids) {
  low      <- task1$negativity[task1$set_id == s & task1$image_type == "neutral"]
  moderate <- task1$negativity[task1$set_id == s & task1$image_type == "moderate"]
  high     <- task1$negativity[task1$set_id == s & task1$image_type == "high"]
  moderate_low_rows[[s]]  <- data.frame(set_id = s, contrast = "moderate_vs_low",  compare_two(moderate, low))
  high_moderate_rows[[s]] <- data.frame(set_id = s, contrast = "high_vs_moderate", compare_two(high, moderate))
  high_low_rows[[s]]      <- data.frame(set_id = s, contrast = "high_vs_low",      compare_two(high, low))
}
for (s in filler_ids) {
  origin  <- task1$negativity[task1$set_id == s & task1$image_type == "origin"]
  variant <- task1$negativity[task1$set_id == s & task1$image_type == "variant"]
  variant_origin_rows[[s]] <- data.frame(set_id = s, contrast = "variant_vs_origin", compare_two(variant, origin))
}
pair_tests <- dplyr::bind_rows(c(moderate_low_rows, high_moderate_rows, high_low_rows, variant_origin_rows)) %>%
  dplyr::mutate(bf10 = mapply(jzs_bf10, t_student, n_1 * n_2 / (n_1 + n_2), n_1 + n_2 - 2),
                evidence = cut(bf10, breaks = c(0, bf_none, bf_difference, Inf), labels = c("no difference", "inconclusive", "difference")))
cat("[analysis] comparisons within pairs:", dim(pair_tests), "\n")   # 400 x 14
# Benjamini-Hochberg adjustment: the two steps, low versus high, filler pairs
pair_tests$family <- ifelse(pair_tests$contrast %in% c("moderate_vs_low", "high_vs_moderate"), "two steps", pair_tests$contrast)
pair_tests$p_bh   <- ave(pair_tests$p, pair_tests$family, FUN = function(p) p.adjust(p, method = "BH"))
table(pair_tests$family)                                    # 100, 200, 100
pair_tests$significant <- pair_tests$p_bh < alpha & pair_tests$diff > 0      # higher in the more negative version

moderate_low  <- pair_tests %>% dplyr::filter(contrast == "moderate_vs_low")
high_moderate <- pair_tests %>% dplyr::filter(contrast == "high_vs_moderate")
high_low      <- pair_tests %>% dplyr::filter(contrast == "high_vs_low")
filler_tests  <- pair_tests %>% dplyr::filter(contrast == "variant_vs_origin")
table(pair_tests$contrast, pair_tests$significant)
table(pair_tests$contrast, pair_tests$evidence)
report("Between-Person Ratings", sprintf("than the low version in %d of the 100 triplets (median g = %.2f", sum(moderate_low$significant), median(moderate_low$g)))
report("Between-Person Ratings", sprintf("than the moderate version in %d (median g = %.2f)", sum(high_moderate$significant), median(high_moderate$g)))
report("Between-Person Ratings", sprintf("Both steps were significant in %d triplets", sum(moderate_low$significant & high_moderate$significant)))
report("Between-Person Ratings", sprintf("(BF10 > 3) in %d triplets between low and moderate level and in %d between moderate and high level",
                                         sum(moderate_low$bf10 > bf_difference), sum(high_moderate$bf10 > bf_difference)))
report("Between-Person Ratings", sprintf("(BF10 < 1/3) in %d and %d, with the rest being inconclusive", sum(moderate_low$bf10 < bf_none), sum(high_moderate$bf10 < bf_none)))
report("Between-Person Ratings", sprintf("in %d triplets (median g = %.2f), with evidence for a difference in %d triplets and evidence for no difference in %d",
                                         sum(high_low$significant), median(high_low$g), sum(high_low$bf10 > bf_difference), sum(high_low$bf10 < bf_none)))
report("Between-Person Ratings", sprintf("%d showed evidence for no difference in negativity between origin and variant, %d showed evidence for a difference, and %d were inconclusive",
                                         sum(filler_tests$bf10 < bf_none), sum(filler_tests$bf10 > bf_difference), sum(filler_tests$evidence == "inconclusive")))

# 3.5 Figure 4 --------------------------------------------------------------
figure4_labels <- c("Moderate Versus Low", "High Versus Moderate", "Filler Pairs")
figure4_data <- pair_tests %>%
  dplyr::filter(contrast != "high_vs_low") %>%
  dplyr::mutate(contrast = factor(contrast, levels = c("moderate_vs_low", "high_vs_moderate", "variant_vs_origin"), labels = figure4_labels),
                evidence = factor(evidence, levels = c("difference", "inconclusive", "no difference"))) %>%
  dplyr::group_by(contrast) %>%
  dplyr::mutate(rank = rank(g, ties.method = "first")) %>%
  dplyr::ungroup()
cat("[filter] comparisons of figure 4:", dim(figure4_data), "\n")   # 300 x 18
figure4_lines <- data.frame(contrast = factor(figure4_labels[c(1, 2, 3, 3)], levels = figure4_labels), g = c(0.5, 0.5, 0.5, -0.5))
figure4 <- ggplot(figure4_data, aes(x = rank, y = g, color = evidence)) +
  geom_hline(yintercept = 0, color = "grey60", linewidth = 0.3) +
  geom_hline(data = figure4_lines, aes(yintercept = g), linetype = "dashed", color = "grey30", linewidth = 0.35) +
  geom_linerange(aes(ymin = g_ci_low, ymax = g_ci_high), linewidth = 0.35, alpha = 0.45) +
  geom_point(size = 0.9) +
  facet_wrap(~ contrast, nrow = 1) +
  scale_color_manual(values = c("difference" = figure_red, "inconclusive" = "grey72", "no difference" = "grey25"),
                     labels = c(expression(BF[10] > 3), expression(BF[10] ~ "From 1/3 to 3"), expression(BF[10] < 1/3))) +
  guides(color = guide_legend(override.aes = list(size = 2.2, alpha = 1, linewidth = 0.6))) +
  scale_y_continuous(breaks = c(-0.5, 0, 0.5, 1, 2, 3, 4), labels = c("-0.5", "0", "0.5", "1", "2", "3", "4")) +
  labs(x = "Pairs (Sorted)", y = "Hedges\u2019s g of Negativity", color = NULL) +
  theme(strip.text = element_text(face = "bold", size = 12))
ggsave(figure_file("Figure4"), figure4, width = 10, height = 4.4, dpi = 300)


# 4. Within-Person Change Ratings -------------------------------------------

# 4.1 Across pairs: linear mixed models -------------------------------------
# One mean per pair type and no intercept, so each coefficient is tested
# against 0 (= no difference). Random effects: pair type per participant;
# intercept per pair (pair_id, 300).
pair_types  <- c("moderate_to_neutral", "moderate_to_high", "filler")
change_data <- task2 %>% dplyr::mutate(pair_type = factor(pair_type, levels = pair_types))
cat("[model data] change ratings:", dim(change_data), "\n") # 18660 x 19
length(unique(change_data$Sub_ID)); length(unique(change_data$pair_id))   # 622, 300

change_model <- lmer(negativity_change ~ 0 + pair_type + (0 + pair_type | Sub_ID) + (1 | pair_id), data = change_data, control = bobyqa)
summary(change_model)
isSingular(change_model); change_model@optinfo$conv$lme4$messages   # FALSE, NULL
report("Within-Person Change Ratings", paste0("in moderate-to-low pairs (", b_text(change_model, "pair_typemoderate_to_neutral"), ") and as more negative"))
report("Within-Person Change Ratings", paste0("in moderate-to-high pairs (", b_text(change_model, "pair_typemoderate_to_high"), "; Figure 5B)"))
report("Within-Person Change Ratings", paste0("slightly above zero (", b_text(change_model, "pair_typefiller")))

arousal_change_model <- lmer(arousal_change ~ 0 + pair_type + (0 + pair_type | Sub_ID) + (1 | pair_id), data = change_data, control = bobyqa)
summary(arousal_change_model)
isSingular(arousal_change_model); arousal_change_model@optinfo$conv$lme4$messages   # FALSE, NULL
report("Within-Person Change Ratings", paste0("in moderate-to-low pairs (", b_text(arousal_change_model, "pair_typemoderate_to_neutral"), ") and as more arousing"))
report("Within-Person Change Ratings", paste0("in moderate-to-high pairs (", b_text(arousal_change_model, "pair_typemoderate_to_high"), "), and the mean change"))
report("Within-Person Change Ratings", paste0("slightly above zero (", b_text(arousal_change_model, "pair_typefiller")))

# 4.2 Within pairs: one-sample t tests, Hedges's g, BF10, intended sign -----
# g = M / SD of the change ratings, with the small-sample correction.
# Intended direction: below 0 for moderate-to-low pairs, above 0 for moderate-to-high pairs.
change_tests <- task2 %>%
  dplyr::group_by(pair_id, set_id, pair_type) %>%
  dplyr::summarise(n = dplyr::n(),
                   negativity_mean = mean(negativity_change), negativity_g = effectsize::hedges_g(negativity_change, mu = 0)$Hedges_g,
                   negativity_t = unname(t.test(negativity_change)$statistic), negativity_p = t.test(negativity_change)$p.value,
                   arousal_mean = mean(arousal_change), arousal_p = t.test(arousal_change)$p.value,
                   n_intended = sum(negativity_intended_sign), prop_intended = mean(negativity_intended_sign), .groups = "drop") %>%
  dplyr::mutate(negativity_bf10 = mapply(jzs_bf10, negativity_t, n, n - 1))
cat("[summarise] change ratings per pair:", dim(change_tests), "\n")   # 300 x 13

triplet_change <- change_tests %>% dplyr::filter(pair_type != "filler") %>%
  dplyr::mutate(direction = ifelse(pair_type == "moderate_to_neutral", -1, 1),
                negativity_significant = p.adjust(negativity_p, method = "BH") < alpha & negativity_mean * direction > 0,
                arousal_significant    = p.adjust(arousal_p, method = "BH") < alpha & arousal_mean * direction > 0)
cat("[filter] triplet pairs:", dim(triplet_change), "\n")   # 200 x 16
change_low    <- triplet_change %>% dplyr::filter(pair_type == "moderate_to_neutral")
change_high   <- triplet_change %>% dplyr::filter(pair_type == "moderate_to_high")
change_filler <- change_tests %>% dplyr::filter(pair_type == "filler")
report("Within-Person Change Ratings", sprintf("in %d of the 100 moderate-to-low pairs (median g = %.2f) and in %d of the 100 moderate-to-high pairs (median g = %.2f)",
                                               sum(change_low$negativity_significant), median(change_low$negativity_g),
                                               sum(change_high$negativity_significant), median(change_high$negativity_g)))
report("Within-Person Change Ratings", sprintf("in %d moderate-to-low and %d moderate-to-high pairs", sum(change_low$arousal_significant), sum(change_high$arousal_significant)))
report("Within-Person Change Ratings", sprintf("%d showed evidence for a change in negativity (BF10 > 3), and %d showed evidence for no change (BF10 < 1/3)",
                                               sum(change_filler$negativity_bf10 > bf_difference), sum(change_filler$negativity_bf10 < bf_none)))


# 5. Convergence of Between- and Within-Person Ratings ----------------------

# 5.1 Difference between the image means and mean change rating -------------
# Both as second image minus first image, so a moderate-to-low pair is
# negative and a moderate-to-high pair positive in both tasks.
negativity_of <- setNames(image_means$negativity, image_means$stimulus_id)
convergence <- change_tests %>%
  dplyr::mutate(first_image  = paste0(set_id, ifelse(pair_type == "filler", "_O", "_M")),
                second_image = paste0(set_id, dplyr::case_when(pair_type == "moderate_to_neutral" ~ "_N", pair_type == "moderate_to_high" ~ "_H", TRUE ~ "_V")),
                task1_diff   = unname(negativity_of[second_image] - negativity_of[first_image]))
cat("[merge] pairs with the Task 1 difference:", dim(convergence), "\n")   # 300 x 16
sum(is.na(convergence$task1_diff))                          # 0
triplet_pairs <- convergence %>% dplyr::filter(pair_type != "filler")
filler_pairs  <- convergence %>% dplyr::filter(pair_type == "filler")

convergence_r <- cor.test(triplet_pairs$task1_diff, triplet_pairs$negativity_mean)
convergence_r                                               # 200 triplet pairs: r = .88, 95% CI [.84, .91]
report("Convergence", sub("0\\.", ".", sprintf("the mean change rating in Task 2, r = %.2f", convergence_r$estimate)))

# 5.2 Agreement on a significant change in the intended direction -----------
task1_significant <- c(setNames(moderate_low$significant, paste0(moderate_low$set_id, "_ML")),
                       setNames(high_moderate$significant, paste0(high_moderate$set_id, "_MH")))[triplet_change$pair_id]
agreement <- table(task1 = task1_significant, task2 = triplet_change$negativity_significant)
agreement
report("Convergence", sprintf("agreed on %d of the 200 pairs (%.2f%%)", sum(diag(agreement)), 100 * sum(diag(agreement)) / 200))
report("Convergence", sprintf("%d pairs were significant in both tasks, %d in neither, %d in Task 1 only, and %d in Task 2 only",
                              agreement["TRUE", "TRUE"], agreement["FALSE", "FALSE"], agreement["TRUE", "FALSE"], agreement["FALSE", "TRUE"]))

# 5.3 Smallest effect size of interest --------------------------------------
# Proportion of responses with the intended sign, predicted from the absolute
# Task 1 difference; unit = pair (200), weighted by the number of responses.
sign_model <- glm(cbind(n_intended, n - n_intended) ~ abs(task1_diff), family = quasibinomial, data = triplet_pairs)
summary(sign_model)
sign_coef <- coef(summary(sign_model))[2, ]
sign_ci   <- sign_coef[["Estimate"]] + c(-1, 1) * qt(.975, df.residual(sign_model)) * sign_coef[["Std. Error"]]
sign_coef[["Pr(>|t|)"]] < .001                              # TRUE
report("Convergence", sprintf("(b = %.2f, SE = %.2f, 95%% CI [%.2f, %.2f], p < .001)", sign_coef[["Estimate"]], sign_coef[["Std. Error"]], sign_ci[1], sign_ci[2]))
smallest_effect <- unname((qlogis(sign_threshold) - coef(sign_model)[1]) / coef(sign_model)[2])
report("Convergence", sprintf("at an absolute difference of %.2f", smallest_effect))
report("Convergence", sprintf("smaller than this estimate in %d of the 100 pairs, with a median absolute difference of %.2f",
                              sum(abs(filler_pairs$task1_diff) < smallest_effect), median(abs(filler_pairs$task1_diff))))

# 5.4 Figure 5 --------------------------------------------------------------
pair_labels   <- c("Low vs. Moderate", "High vs. Moderate", "Variant vs. Origin")
pair_colors   <- setNames(type_colors[c("Low", "High", "Variant")], pair_labels)
pair_outlines <- setNames(type_outlines[c("Low", "High", "Variant")], pair_labels)
figure5_data <- convergence %>%
  dplyr::mutate(pair_label = factor(pair_type, levels = pair_types, labels = pair_labels)) %>%
  dplyr::arrange(pair_type == "filler", set_id, pair_label)   # fixed order, so the random jitter of the dots is always the same
task1_p <- c(coef(summary(negativity_model))[2:3, 5], coef(summary(filler_negativity_model))[2, 5])
task2_p <- coef(summary(change_model))[, 5]
task1_marks <- data.frame(pair_label = factor(pair_labels, levels = pair_labels), label = dplyr::case_when(task1_p < .001 ~ "***", task1_p < .01 ~ "**", task1_p < .05 ~ "*", TRUE ~ "ns"))
task2_marks <- data.frame(pair_label = factor(pair_labels, levels = pair_labels), label = dplyr::case_when(task2_p < .001 ~ "***", task2_p < .01 ~ "**", task2_p < .05 ~ "*", TRUE ~ "ns"))
task1_marks; task2_marks

figure5a <- ggplot(figure5_data, aes(x = pair_label, y = task1_diff)) +
  geom_hline(yintercept = 0, color = "grey50", linewidth = 0.3) +
  geom_point(aes(fill = pair_label, color = pair_label), position = position_jitter(width = 0.16, height = 0, seed = 1205), shape = 21, stroke = 0.35, size = 1.1, alpha = 0.85, show.legend = FALSE) +
  geom_boxplot(width = 0.5, outlier.shape = NA, fill = NA, linewidth = 0.4) +
  stat_summary(fun = mean, geom = "point", shape = 23, fill = "white", color = "black", size = 2.4, stroke = 0.8) +
  geom_text(data = task1_marks, aes(y = 5.9, label = label), vjust = 0.25, size = 4) +
  scale_fill_manual(values = pair_colors) + scale_color_manual(values = pair_outlines) +
  scale_x_discrete(labels = c("Low", "High", "Variant")) +
  scale_y_continuous(limits = c(-6.5, 6.5), breaks = seq(-6, 6, 2)) +
  labs(x = NULL, y = "Task 1: Difference Between Negativity Means")
figure5b <- ggplot(figure5_data, aes(x = pair_label, y = negativity_mean)) +
  geom_hline(yintercept = 0, color = "grey50", linewidth = 0.3) +
  geom_point(aes(fill = pair_label, color = pair_label), position = position_jitter(width = 0.16, height = 0, seed = 1205), shape = 21, stroke = 0.35, size = 1.1, alpha = 0.85, show.legend = FALSE) +
  geom_boxplot(width = 0.5, outlier.shape = NA, fill = NA, linewidth = 0.4) +
  stat_summary(fun = mean, geom = "point", shape = 23, fill = "white", color = "black", size = 2.4, stroke = 0.8) +
  geom_text(data = task2_marks, aes(y = 4.4, label = label), vjust = 0.25, size = 4) +
  scale_fill_manual(values = pair_colors) + scale_color_manual(values = pair_outlines) +
  scale_x_discrete(labels = c("Low", "High", "Variant")) +
  scale_y_continuous(limits = c(-4, 4.7), breaks = seq(-4, 4, 2)) +
  labs(x = NULL, y = "Task 2: Mean Negativity Change Rating")
figure5c <- ggplot(figure5_data, aes(x = task1_diff, y = negativity_mean, fill = pair_label, color = pair_label)) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey70", linewidth = 0.3) +
  geom_point(shape = 21, stroke = 0.45, size = 1.6, alpha = 0.9) +
  geom_smooth(data = dplyr::filter(figure5_data, pair_type != "filler"), mapping = aes(x = task1_diff, y = negativity_mean), inherit.aes = FALSE,
              method = "lm", formula = y ~ x, se = FALSE, color = "black", linewidth = 0.6, show.legend = FALSE) +   # line and r: the 200 triplet pairs
  annotate("text", x = -6.3, y = 3.7, hjust = 0, size = 3.6, parse = TRUE, label = sprintf("italic(r) == '%s'", sub("0\\.", ".", sprintf("%.2f", convergence_r$estimate)))) +
  scale_fill_manual(values = pair_colors) + scale_color_manual(values = pair_outlines) +
  guides(fill = guide_legend(override.aes = list(size = 2.6))) +
  scale_x_continuous(breaks = seq(-6, 6, 2)) + scale_y_continuous(breaks = seq(-4, 4, 2)) +
  coord_cartesian(xlim = c(-6.5, 6.5), ylim = c(-4, 4)) +
  labs(x = "Task 1: Difference Between Negativity Means", y = "Task 2: Mean Negativity Change Rating", fill = NULL, color = NULL)
figure5 <- patchwork::wrap_plots(figure5a, figure5b, figure5c, nrow = 1, widths = c(1, 1, 1.25), guides = "collect") +
  patchwork::plot_annotation(tag_levels = "A") & theme(legend.position = "bottom", plot.tag = element_text(face = "bold"))
ggsave(figure_file("Figure5"), figure5, width = 11.5, height = 4.6, dpi = 300)


# 6. Identification of Localization Change ----------------------------------

# 6.1 Accuracy per pair and the criterion -----------------------------------
# Criterion: accuracy reliably above .625.
localization <- task2 %>%
  dplyr::group_by(pair_id, set_id, pair_type) %>%
  dplyr::summarise(n = dplyr::n(), n_correct = sum(loc_correct), accuracy = mean(loc_correct), .groups = "drop") %>%
  dplyr::mutate(ci_low  = mapply(function(k, n) binom.test(k, n)$conf.int[1], n_correct, n),
                ci_high = mapply(function(k, n) binom.test(k, n)$conf.int[2], n_correct, n),
                p_criterion = mapply(function(k, n) binom.test(k, n, p = loc_threshold, alternative = "greater")$p.value, n_correct, n),
                meets_criterion = p_criterion < alpha)
cat("[summarise] localization per pair:", dim(localization), "\n")   # 300 x 10
accuracy_m <- tapply(localization$accuracy, localization$pair_type, mean)
meets_n    <- tapply(localization$meets_criterion, localization$pair_type, sum)
report("Localization", sub("0\\.", ".", sprintf("Mean accuracy across all image pairs was %.2f", mean(localization$accuracy))))
report("Localization", gsub("0\\.", ".", sprintf("met by %d moderate-to-low pairs (M = %.2f), %d moderate-to-high pairs (M = %.2f), and %d filler pairs (M = %.2f)",
                                                 meets_n["moderate_to_neutral"], accuracy_m["moderate_to_neutral"], meets_n["moderate_to_high"], accuracy_m["moderate_to_high"],
                                                 meets_n["filler"], accuracy_m["filler"])))

# 6.2 Correlations across the 200 triplet pairs -----------------------------
triplet_accuracy <- localization %>% dplyr::filter(pair_type != "filler") %>%
  dplyr::left_join(dplyr::select(triplet_pairs, pair_id, task1_diff, negativity_mean, prop_intended), by = "pair_id") %>%
  dplyr::mutate(accuracy = round(accuracy, 4), task1_diff = round(task1_diff, 4))
cat("[merge] accuracy and ratings of the triplet pairs:", dim(triplet_accuracy), "\n")   # 200 x 13
r_difference <- cor.test(triplet_accuracy$accuracy, abs(triplet_accuracy$task1_diff))
r_change     <- cor.test(triplet_accuracy$accuracy, abs(triplet_accuracy$negativity_mean))
r_sign       <- cor.test(triplet_accuracy$accuracy, triplet_accuracy$prop_intended)
c(r_difference$p.value, r_change$p.value, r_sign$p.value)   # .289, < .001, < .001
report("Localization", gsub("0\\.", ".", sprintf("in Task 1 (r = %.2f, p = %.3f)", r_difference$estimate, r_difference$p.value)))
report("Localization", gsub("= 0\\.", "= .", sprintf("absolute mean change rating (r = %.2f, p < .001)", r_change$estimate)))
report("Localization", gsub("= 0\\.", "= .", sprintf("with the intended sign (r = %.2f, p < .001)", r_sign$estimate)))

# 6.3 Between participants: average localization accuracy -------------------
# accuracy_10 = a participant's proportion of correct locations over the 30
# pairs of Task 2 (filler pairs included), centered, in units of .10.
person_accuracy <- task2 %>%
  dplyr::group_by(Sub_ID) %>%
  dplyr::summarise(accuracy = mean(loc_correct), .groups = "drop") %>%
  dplyr::mutate(accuracy_10 = (accuracy - mean(accuracy)) / .10)
cat("[summarise] accuracy per participant:", dim(person_accuracy), "\n")   # 622 x 3
triplet_moderation <- triplet_data %>% dplyr::left_join(person_accuracy, by = "Sub_ID")
change_moderation  <- change_data  %>% dplyr::left_join(person_accuracy, by = "Sub_ID") %>%
  # located_within = located (1) or not (0) in this trial, minus the participant's own proportion
  dplyr::mutate(located_within = loc_correct - accuracy)
cat("[merge] Task 1 with accuracy:", dim(triplet_moderation), "| Task 2 with accuracy:", dim(change_moderation), "\n")   # 18646 x 23 | 18660 x 22

accuracy_task1 <- lmer(negativity ~ (step_moderate + step_high) * accuracy_10 + (1 | Sub_ID) + (1 + step_moderate + step_high | set_id),
                       data = triplet_moderation, control = bobyqa)
summary(accuracy_task1); isSingular(accuracy_task1)         # FALSE
report("Localization", paste0("with higher average accuracy in Task 1 (", b_text(accuracy_task1, "step_moderate:accuracy_10")))
report("Localization", paste0("from the moderate to the high version (", b_text(accuracy_task1, "step_high:accuracy_10")))

accuracy_task2 <- lmer(negativity_change ~ 0 + pair_type + pair_type:accuracy_10 + (0 + pair_type | Sub_ID) + (1 | pair_id),
                       data = change_moderation, control = bobyqa)
summary(accuracy_task2); isSingular(accuracy_task2)         # FALSE
report("Localization", paste0("(moderate-to-low pairs: ", b_text(accuracy_task2, "pair_typemoderate_to_neutral:accuracy_10")))
report("Localization", paste0("moderate-to-high pairs: ", b_text(accuracy_task2, "pair_typemoderate_to_high:accuracy_10")))
report("Localization", paste0("lower change ratings for the filler pairs (", b_text(accuracy_task2, "pair_typefiller:accuracy_10")))

# 6.4 Within participants: change located in the trial ----------------------
located_task2 <- lmer(negativity_change ~ 0 + pair_type + pair_type:located_within + (0 + pair_type | Sub_ID) + (1 | pair_id),
                      data = change_moderation, control = bobyqa)
summary(located_task2); isSingular(located_task2)           # FALSE
report("Localization", paste0("(moderate-to-low pairs: ", b_text(located_task2, "pair_typemoderate_to_neutral:located_within")))
report("Localization", paste0("moderate-to-high pairs: ", b_text(located_task2, "pair_typemoderate_to_high:located_within")))
report("Localization", paste0("did not depend on locating the change (", b_text(located_task2, "pair_typefiller:located_within")))

# Response with the intended sign: mixed logistic model, triplet pairs only.
sign_data <- change_moderation %>% dplyr::filter(pair_type != "filler") %>% dplyr::mutate(pair_type = droplevels(pair_type))
cat("[filter] triplet pair judgments:", dim(sign_data), "\n")   # 12440 x 22
located_sign <- glmer(negativity_intended_sign ~ 0 + pair_type + pair_type:located_within + (1 | Sub_ID) + (1 | pair_id),
                      family = binomial, data = sign_data, control = glmerControl(optimizer = "bobyqa"))
summary(located_sign); isSingular(located_sign)             # FALSE

# 6.5 Table 3 ----------------------------------------------------
table3_rows <- rbind(coef(summary(accuracy_task1))[5:6, c(1, 2, 5)], coef(summary(accuracy_task2))[4:6, c(1, 2, 5)],
                     coef(summary(located_task2))[4:6, c(1, 2, 5)], coef(summary(located_sign))[3:4, c(1, 2, 4)])
rownames(table3_rows)                                       # the 10 interaction terms
table3 <- data.frame(term = c("Step from low to moderate × accuracy", "Step from moderate to high × accuracy",
                              "Moderate-to-low pairs × accuracy", "Moderate-to-high pairs × accuracy", "Filler pairs × accuracy",
                              "Moderate-to-low pairs × located", "Moderate-to-high pairs × located", "Filler pairs × located",
                              "Moderate-to-low pairs × located", "Moderate-to-high pairs × located"),
                     beta = table3_rows[, 1], se = table3_rows[, 2], p = table3_rows[, 3],
                     n = rep(c(nrow(triplet_moderation), nrow(change_moderation), nrow(sign_data)), c(2, 6, 2)), row.names = NULL) %>%
  dplyr::mutate(ci_low = beta - qnorm(.975) * se, ci_high = beta + qnorm(.975) * se,
                b_shown = sprintf("%.2f", beta), se_shown = sprintf("%.2f", se), ci_shown = sprintf("[%.2f, %.2f]", ci_low, ci_high),
                p_shown = ifelse(p < .001, "< .001", sub("0\\.", ".", sprintf("%.3f", p))),
                or_shown = ifelse(dplyr::row_number() > 8, sprintf("%.2f [%.2f, %.2f]", exp(beta), exp(ci_low), exp(ci_high)), ""))
print(table3[, c("term", "b_shown", "se_shown", "ci_shown", "p_shown", "or_shown")])
or_text <- sprintf("OR = %.2f, 95%% CI [%.2f, %.2f], p %s", exp(table3$beta), exp(table3$ci_low), exp(table3$ci_high), table3$p_shown)
report("Localization", paste0("(moderate-to-low pairs: ", or_text[9]))
report("Localization", paste0("moderate-to-high pairs: ", or_text[10]))


# 7. Recommended Image Library ----------------------------------------------

# 7.1 Triplets --------------------------------------------------------------
# Retained: both pairs meet the localization criterion, no step has BF10 < 1/3,
# and no image has a mean authenticity below 5.
triplet_rules <- data.frame(set_id = triplet_ids) %>%
  dplyr::mutate(not_located   = set_id %in% localization$set_id[!localization$meets_criterion],
                no_step       = set_id %in% c(moderate_low$set_id[moderate_low$bf10 < bf_none], high_moderate$set_id[high_moderate$bf10 < bf_none]),
                not_authentic = set_id %in% image_means$set_id[image_means$authenticity < authenticity_floor],
                retained      = !not_located & !no_step & !not_authentic)
cat("[analysis] rules, triplets:", dim(triplet_rules), "\n")   # 100 x 5
table(not_located = triplet_rules$not_located, no_step = triplet_rules$no_step)
sum(triplet_rules$not_authentic); sum(triplet_rules$not_authentic & !triplet_rules$not_located & !triplet_rules$no_step)   # 3 and 0

# 7.2 Filler pairs ----------------------------------------------------------
filler_rules <- data.frame(set_id = filler_ids) %>%
  dplyr::mutate(not_located   = set_id %in% localization$set_id[!localization$meets_criterion],
                difference    = set_id %in% filler_tests$set_id[filler_tests$bf10 > bf_difference],
                not_authentic = set_id %in% image_means$set_id[image_means$authenticity < authenticity_floor],
                retained      = !not_located & !difference & !not_authentic)
cat("[analysis] rules, filler pairs:", dim(filler_rules), "\n")   # 100 x 5
table(not_located = filler_rules$not_located, difference = filler_rules$difference)

report("Recommended Image Library", sprintf("%d triplets and %d filler pairs met the criteria", sum(triplet_rules$retained), sum(filler_rules$retained)))
report("Recommended Image Library", sprintf("Of the %d triplets that did not, %d failed the localization criterion, %d showed evidence for no difference at one change step at least, and %d failed both criteria",
                                            sum(!triplet_rules$retained), sum(triplet_rules$not_located & !triplet_rules$no_step),
                                            sum(!triplet_rules$not_located & triplet_rules$no_step), sum(triplet_rules$not_located & triplet_rules$no_step)))
report("Recommended Image Library", sprintf("Of the %d filler pairs that did not, %d failed the localization criterion, %d showed evidence for a difference in negativity, and %d contained an image with authenticity below 5",
                                            sum(!filler_rules$retained), sum(filler_rules$not_located), sum(filler_rules$difference),
                                            sum(filler_rules$not_authentic & !filler_rules$not_located & !filler_rules$difference)))

# 7.3 the recommended library ---------------------------------
retained_ids    <- c(triplet_rules$set_id[triplet_rules$retained], filler_rules$set_id[filler_rules$retained])
retained_scenes <- scenes %>% dplyr::filter(set_id %in% retained_ids)
cat("[filter] recommended scenes:", dim(retained_scenes), "\n")   # 143 x 3
retained_category <- table(retained_scenes$category)
retained_quadrant <- table(retained_scenes$category == "Filler", retained_scenes$cue_quadrant)
report("Recommended Image Library", sprintf("contains %d triplets of environmental threats, %d of injury, %d of objects, and %d of social situations",
                                            retained_category["Environmental"], retained_category["Injury"], retained_category["Objects"], retained_category["Social"]))
report("Recommended Image Library", sprintf("the top left in %d triplets, the top right in %d, the bottom left in %d, and the bottom right in %d",
                                            retained_quadrant["FALSE", "TL"], retained_quadrant["FALSE", "TR"], retained_quadrant["FALSE", "BL"], retained_quadrant["FALSE", "BR"]))
report("Recommended Image Library", sprintf("the top left in %d, the top right in %d, the bottom left in %d, and the bottom right in %d",
                                            retained_quadrant["TRUE", "TL"], retained_quadrant["TRUE", "TR"], retained_quadrant["TRUE", "BL"], retained_quadrant["TRUE", "BR"]))
retained_images <- image_means %>% dplyr::filter(set_id %in% retained_ids)
cat("[filter] recommended images:", dim(retained_images), "\n")   # 349 x 13
retained_negativity <- retained_images %>% dplyr::group_by(image_type) %>%
  dplyr::summarise(text = sprintf("%.2f (SD = %.2f)", mean(negativity), sd(negativity)), .groups = "drop") %>% dplyr::pull(text)
report("Recommended Image Library", sprintf("mean negativity was %s for the low versions, %s for the moderate versions, and %s for the high versions",
                                            retained_negativity[1], retained_negativity[2], retained_negativity[3]))
report("Recommended Image Library", sprintf("it was %s for the origins and %s for the variants", retained_negativity[4], retained_negativity[5]))
report("Recommended Image Library", sprintf("Across the %d recommended images, mean authenticity was %.2f (SD = %.2f), with a minimum of %.2f",
                                            nrow(retained_images), mean(retained_images$authenticity), sd(retained_images$authenticity), min(retained_images$authenticity)))

# 8. Supplementary Material S1: exploratory affect clusters -----------------

# Table S1 as printed: number (and row percentage) of images per cluster
cluster_total  <- table(image_means$cluster)
type_percent   <- 100 * prop.table(cluster_by_type, 1)
category_total <- table(triplet_images$category)
category_percent <- 100 * prop.table(cluster_by_category, 1)
category_percent
tableS1 <- rbind(
  c("All images", 500, sprintf("%d (%.0f%%)", cluster_total, 100 * cluster_total / 500)),
  c("Negativity, M (SD)", "", sprintf("%.2f (%.2f)", cluster_summary$negativity_m, cluster_summary$negativity_sd)),
  c("Arousal, M (SD)", "", sprintf("%.2f (%.2f)", cluster_summary$arousal_m, cluster_summary$arousal_sd)),
  c("Low version",      100, sprintf("%d (%.0f%%)", cluster_by_type["Low", ],      type_percent["Low", ])),
  c("Moderate version", 100, sprintf("%d (%.0f%%)", cluster_by_type["Moderate", ], type_percent["Moderate", ])),
  c("High version",     100, sprintf("%d (%.0f%%)", cluster_by_type["High", ],     type_percent["High", ])),
  c("Filler origin",    100, sprintf("%d (%.0f%%)", cluster_by_type["Origin", ],   type_percent["Origin", ])),
  c("Filler variant",   100, sprintf("%d (%.0f%%)", cluster_by_type["Variant", ],  type_percent["Variant", ])),
  c("Environmental threats", category_total["Environmental"], sprintf("%d (%.0f%%)", cluster_by_category["Environmental", ], category_percent["Environmental", ])),
  c("Injury",                category_total["Injury"],        sprintf("%d (%.0f%%)", cluster_by_category["Injury", ],        category_percent["Injury", ])),
  c("Objects",               category_total["Objects"],       sprintf("%d (%.0f%%)", cluster_by_category["Objects", ],       category_percent["Objects", ])),
  c("Social situations",     category_total["Social"],        sprintf("%d (%.0f%%)", cluster_by_category["Social", ],        category_percent["Social", ])))
colnames(tableS1) <- c("row", "n", cluster_labels)
tableS1 <- as.data.frame(tableS1)
print(tableS1)
report("S1", sprintf("low negativity and low arousal (%.0f%%)", type_percent["Low", 1]))
report("S1", sprintf("high negativity and high arousal (%.0f%%), whereas", type_percent["High", 4]))
report("S1", sprintf("moderate negativity and low arousal (%.0f%%) and the cluster of high negativity and high arousal (%.0f%%)", type_percent["Moderate", 2], type_percent["Moderate", 4]))
report("S1", sprintf("largest for injury (%.0f%%) and smallest for objects (%.0f%%)", category_percent["Injury", 4], category_percent["Objects", 4]))


# 9. Supplementary Material S2: demographic characteristics -----------------

# 9.1 Coding ----------------------------------------------------------------
# Race: White, Black, or Asian if only that category was selected; every other
# answer is “other or multiple”.
race_columns <- c("race_american_indian_alaska_native", "race_asian", "race_black", "race_native_hawaiian_pacific_islander", "race_white", "race_mixed", "race_other")
demographics <- analyzed %>%
  dplyr::mutate(n_race     = rowSums(dplyr::across(dplyr::all_of(race_columns)) == 1),
                race_group = dplyr::case_when(n_race == 1 & race_white == 1 ~ "White", n_race == 1 & race_black == 1 ~ "Black",
                                              n_race == 1 & race_asian == 1 ~ "Asian", n_race >= 1 ~ "Other or multiple")) %>%
  dplyr::transmute(Sub_ID,
                   age_10     = (age - mean(age, na.rm = TRUE)) / 10,                                   # per 10 years, centered
                   woman      = dplyr::case_when(gender == "woman" ~ 1, gender == "man" ~ 0),
                   hispanic   = dplyr::case_when(hispanic == "yes" ~ 1, hispanic == "no" ~ 0),
                   bachelor   = dplyr::case_when(education == "prefer not to answer" ~ NA_real_, grepl("bachelor|graduate", education) ~ 1, TRUE ~ 0),
                   race_group,
                   black      = as.integer(race_group == "Black"), asian = as.integer(race_group == "Asian"), other_race = as.integer(race_group == "Other or multiple"))
cat("[recode] demographic characteristics:", dim(demographics), "\n")   # 622 x 9
table(demographics$race_group)                              # Asian 154, Black 177, Other or multiple 99, White 182
triplet_demographics <- triplet_data %>% dplyr::left_join(demographics, by = "Sub_ID")
change_demographics  <- change_data  %>% dplyr::left_join(demographics, by = "Sub_ID")
cat("[merge] Task 1 with characteristics:", dim(triplet_demographics), "| Task 2:", dim(change_demographics), "\n")   # 18646 x 29 | 18660 x 27

# 9.2 Models ----------------------------------------------------------------
# Each characteristic as a moderator of the steps (Task 1) and of the change ratings (Task 2).
age_task1       <- lmer(negativity ~ (step_moderate + step_high) * age_10   + (1 | Sub_ID) + (1 + step_moderate + step_high | set_id), data = triplet_demographics, control = bobyqa)
gender_task1    <- lmer(negativity ~ (step_moderate + step_high) * woman    + (1 | Sub_ID) + (1 + step_moderate + step_high | set_id), data = triplet_demographics, control = bobyqa)
hispanic_task1  <- lmer(negativity ~ (step_moderate + step_high) * hispanic + (1 | Sub_ID) + (1 + step_moderate + step_high | set_id), data = triplet_demographics, control = bobyqa)
education_task1 <- lmer(negativity ~ (step_moderate + step_high) * bachelor + (1 | Sub_ID) + (1 + step_moderate + step_high | set_id), data = triplet_demographics, control = bobyqa)
race_task1      <- lmer(negativity ~ (step_moderate + step_high) * (black + asian + other_race) + (1 | Sub_ID) + (1 + step_moderate + step_high | set_id), data = triplet_demographics, control = bobyqa)

age_task2       <- lmer(negativity_change ~ 0 + pair_type + pair_type:age_10   + (0 + pair_type | Sub_ID) + (1 | pair_id), data = change_demographics, control = bobyqa)
gender_task2    <- lmer(negativity_change ~ 0 + pair_type + pair_type:woman    + (0 + pair_type | Sub_ID) + (1 | pair_id), data = change_demographics, control = bobyqa)
hispanic_task2  <- lmer(negativity_change ~ 0 + pair_type + pair_type:hispanic + (0 + pair_type | Sub_ID) + (1 | pair_id), data = change_demographics, control = bobyqa)
education_task2 <- lmer(negativity_change ~ 0 + pair_type + pair_type:bachelor + (0 + pair_type | Sub_ID) + (1 | pair_id), data = change_demographics, control = bobyqa)
race_task2      <- lmer(negativity_change ~ 0 + pair_type + pair_type:(black + asian + other_race) + (0 + pair_type | Sub_ID) + (1 | pair_id), data = change_demographics, control = bobyqa)

demographic_models <- list(Age = age_task1, Age = age_task2, Gender = gender_task1, Gender = gender_task2, Ethnicity = hispanic_task1, Ethnicity = hispanic_task2,
                           Education = education_task1, Education = education_task2, Race = race_task1, Race = race_task2)
sapply(demographic_models, isSingular)                      # all FALSE
sapply(demographic_models, nobs)                            # ratings per model

# 9.3 Table S2 as printed --------------------------
moderation <- dplyr::bind_rows(lapply(demographic_models, function(m) {
  rows <- coef(summary(m)); rows <- rows[grepl(":", rownames(rows)), ]
  data.frame(term = rownames(rows), beta = rows[, 1], se = rows[, 2], p = rows[, 5], n = nobs(m), row.names = NULL)
}), .id = "characteristic") %>%
  dplyr::mutate(p_adjusted = p.adjust(p, method = "BH"),    # one family: all 35 terms
                ci_low = beta - qnorm(.975) * se, ci_high = beta + qnorm(.975) * se,
                effect = dplyr::case_when(grepl("step_moderate", term) ~ "Task 1: low to moderate", grepl("step_high", term) ~ "Task 1: moderate to high",
                                          grepl("to_neutral", term) ~ "Task 2: moderate-to-low pairs", grepl("to_high", term) ~ "Task 2: moderate-to-high pairs",
                                          TRUE ~ "Task 2: filler pairs"),
                group = dplyr::case_when(grepl("black", term) ~ "Race (Black)", grepl("asian", term) ~ "Race (Asian)", grepl("other_race", term) ~ "Race (Other or multiple)",
                                         TRUE ~ characteristic),
                group = factor(group, levels = c("Age", "Gender", "Ethnicity", "Education", "Race (Black)", "Race (Asian)", "Race (Other or multiple)")),
                b_shown = sub("-0.00", "0.00", sprintf("%.2f", beta), fixed = TRUE),   # no minus sign for a rounded zero
                se_shown = sprintf("%.2f", se), ci_shown = sprintf("[%.2f, %.2f]", ci_low, ci_high),
                p_shown = ifelse(p < .001, "< .001", sub("0\\.", ".", sprintf("%.3f", p))),
                p_adjusted_shown = ifelse(p_adjusted < .001, "< .001", sub("0\\.", ".", sprintf("%.3f", p_adjusted)))) %>%
  dplyr::arrange(group)
cat("[analysis] moderation terms:", dim(moderation), "\n")  # 35 x 16
print(moderation[, c("group", "effect", "b_shown", "se_shown", "ci_shown", "p_shown", "p_adjusted_shown")])
sum(moderation$p_adjusted < alpha)                          # 6
s2_text <- sprintf("b = %.2f, adjusted p %s", moderation$beta, sub("^\\.", "= .", moderation$p_adjusted_shown))
s2_row  <- paste(moderation$group, moderation$effect)
report("S2", paste0("for Black than for White participants (", s2_text[s2_row == "Race (Black) Task 1: low to moderate"], "). In Task 2"))
report("S2", paste0("was smaller for women than for men (", s2_text[s2_row == "Gender Task 2: moderate-to-low pairs"]))
report("S2", paste0("and for Black than for White participants (", s2_text[s2_row == "Race (Black) Task 2: moderate-to-low pairs"], "). The mean"))
report("S2", paste0("slightly higher for women than for men (", s2_text[s2_row == "Gender Task 2: filler pairs"]))
report("S2", paste0("than for participants without one (", s2_text[s2_row == "Education Task 2: filler pairs"]))
report("S2", paste0("and for Black than for White participants (", s2_text[s2_row == "Race (Black) Task 2: filler pairs"], "). No characteristic"))
# “No characteristic moderated the difference between the moderate and the high versions in either task”
min(moderation$p_adjusted[moderation$effect %in% c("Task 1: moderate to high", "Task 2: moderate-to-high pairs")])   # .560

# 10. Write the tables ------------------------------------------------------

write.csv(image_norms,   table_file("ImageNorms"),         row.names = FALSE)   # section 2.1
write.csv(table2,        table_file("Table2"),             row.names = FALSE)
write.csv(table3,        table_file("Table3"),             row.names = FALSE)
write.csv(tableS1,       table_file("TableS1"),            row.names = FALSE)
write.csv(moderation,    table_file("TableS2"),            row.names = FALSE)
write.csv(pair_tests,    table_file("WithinPairTests"),    row.names = FALSE)   # Figure 4 and section 3.4
write.csv(localization,  table_file("Localization"),       row.names = FALSE)   # section 6.1
write.csv(dplyr::bind_rows(triplet_rules, filler_rules), table_file("RecommendedLibrary"), row.names = FALSE)   # section 7
write.csv(reported,      table_file("ReportedNumbers"),    row.names = FALSE)   # every reported statement, in the order of the text
cat("[write] 9 tables and 4 figures saved in:", out_dir, "\n")
cat("[done] reported statements:", nrow(reported), "\n")

sessionInfo()
sink()
