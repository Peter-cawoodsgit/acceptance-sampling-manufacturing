# ============================================================
# Acceptance Sampling Analysis on Manufacturing Production Lots
# ============================================================
# Author: Peter Tadiwanashe Kawudzu
# Course: Statistical Quality Control (BSc Applied Statistics, UZ)
#
# Dataset: "Predicting Manufacturing Defects Dataset" (Kaggle,
#          rabieelkharoua). Each row represents one production
#          run (lot). ProductionVolume = lot size N. DefectRate =
#          the lot's true percentage of nonconforming units.
#
# Goal: Design a single sampling plan (n, c) against stated
#       AQL/LQL targets, derive its theoretical OC curve, then
#       apply the plan to every lot in the dataset by drawing an
#       actual inspection sample from each lot (using the lot's
#       real defect rate) and recording the accept/reject
#       decision. Compare the empirical acceptance behaviour
#       against the theoretical OC curve, and quantify the
#       operational and financial consequences of the plan.
# ============================================================

set.seed(2026)  # reproducibility

# ---- 0. Setup -------------------------------------------------

data_path   <- "data/manufacturing_defect_dataset.csv"
output_dir  <- "output"
if (!dir.exists(output_dir)) dir.create(output_dir)

lots <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Rows (lots):", nrow(lots), "\n")
cat("Columns:", paste(names(lots), collapse = ", "), "\n\n")

# DefectRate is stored as a percentage (e.g. 3.12 means 3.12%).
# Convert to a proportion for binomial calculations.
lots$p_true <- lots$DefectRate / 100
lots$N      <- lots$ProductionVolume

cat("Lot size (N) range:        ", range(lots$N), "\n")
cat("True defect rate (%) range:", round(range(lots$DefectRate), 3), "\n\n")


# ---- 1. Design the sampling plan -------------------------------
# Quality targets (typical SQC course conventions):
#   AQL  (Acceptable Quality Level)  = 1.5%  -> producer's risk  alpha = 0.05
#   LQL  (Limiting Quality Level)    = 6.5%  -> consumer's risk  beta  = 0.10
#
# We search for the smallest sample size n and acceptance number c
# such that:
#   P(accept | p = AQL) >= 1 - alpha   (protect the producer)
#   P(accept | p = LQL) <= beta        (protect the consumer)
#
# Acceptance probability under a single sampling plan (binomial
# inspection, no replacement approximated by binomial since N >> n
# for almost all lots):
#   Pa(p) = P(X <= c) = pbinom(c, n, p)

AQL   <- 0.015
LQL   <- 0.065
alpha <- 0.05
beta  <- 0.10

Pa <- function(n, c, p) pbinom(c, n, p)

design_plan <- function(AQL, LQL, alpha, beta, n_max = 500, c_max = 20) {
  best <- NULL
  for (c in 0:c_max) {
    n_candidate <- NA
    for (n in (c + 1):n_max) {
      if (Pa(n, c, AQL) >= (1 - alpha) && Pa(n, c, LQL) <= beta) {
        n_candidate <- n
        break
      }
    }
    if (!is.na(n_candidate)) {
      if (is.null(best) || n_candidate < best$n) {
        best <- list(n = n_candidate, c = c)
      }
    }
  }
  best
}

plan <- design_plan(AQL, LQL, alpha, beta)
n <- plan$n
c <- plan$c

cat("=== Sampling Plan Design ===\n")
cat(sprintf("AQL = %.1f%%, alpha (producer's risk) = %.2f\n", AQL * 100, alpha))
cat(sprintf("LQL = %.1f%%, beta  (consumer's risk)  = %.2f\n", LQL * 100, beta))
cat(sprintf("Selected plan: n = %d, c = %d\n", n, c))
cat(sprintf("  P(accept | p = AQL) = %.4f  (target >= %.2f)\n", Pa(n, c, AQL), 1 - alpha))
cat(sprintf("  P(accept | p = LQL) = %.4f  (target <= %.2f)\n\n", Pa(n, c, LQL), beta))


# ---- 2. Theoretical OC curve -----------------------------------

p_grid    <- seq(0, 0.12, by = 0.0005)
Pa_theory <- Pa(n, c, p_grid)

oc_theory <- data.frame(p = p_grid, Pa = Pa_theory)

# Indifference quality (p at which Pa = 0.50) — useful single
# summary statistic for the plan's discriminating power
p50 <- p_grid[which.min(abs(Pa_theory - 0.5))]
cat(sprintf("Indifference quality level (Pa = 0.50): p ≈ %.4f (%.2f%%)\n\n", p50, p50 * 100))


# ---- 3. Apply the plan to every lot in the dataset --------------
# For each lot:
#   - sample size used = min(n, N)  [cannot inspect more than the
#     lot contains; this affects 'undersized' lots]
#   - draw an inspection sample using rbinom(1, n_used, p_true) to
#     get the number of defectives found
#   - accept if defectives_found <= c, else reject

lots$n_used <- pmin(n, lots$N)
lots$undersized_lot <- lots$n_used < n

lots$defectives_found <- mapply(function(n_i, p_i) rbinom(1, n_i, p_i),
                                 lots$n_used, lots$p_true)

lots$decision <- ifelse(lots$defectives_found <= c, "Accept", "Reject")

cat("=== Plan Applied to", nrow(lots), "Production Lots ===\n")
cat("Lots smaller than n (sample capped at lot size):", sum(lots$undersized_lot), "\n")
print(table(lots$decision))
cat(sprintf("Overall empirical acceptance rate: %.2f%%\n\n",
            100 * mean(lots$decision == "Accept")))


# ---- 4. Empirical vs theoretical OC curve ------------------------
# Bin lots by true defect rate and compute the empirical
# acceptance proportion in each bin, to check the plan's real-data
# behaviour against the theoretical curve derived in Section 2.

bin_width <- 0.005
breaks    <- seq(0, 0.05 + bin_width, by = bin_width)
lots$p_bin <- cut(lots$p_true, breaks = breaks, include.lowest = TRUE)

empirical_oc <- aggregate(decision == "Accept" ~ p_bin, data = lots, FUN = mean)
names(empirical_oc) <- c("p_bin", "empirical_Pa")

# Derive each bin's midpoint directly from its label so the mapping
# stays correct even if some bins contain zero lots (and are
# therefore absent from the aggregated table).
bin_nums <- regmatches(as.character(empirical_oc$p_bin),
                        gregexpr("[0-9.]+", as.character(empirical_oc$p_bin)))
empirical_oc$p_lower  <- sapply(bin_nums, function(x) as.numeric(x[1]))
empirical_oc$p_upper  <- sapply(bin_nums, function(x) as.numeric(x[2]))
empirical_oc$p_center <- (empirical_oc$p_lower + empirical_oc$p_upper) / 2

cat("=== Empirical Acceptance Rate by True Defect-Rate Bin ===\n")
print(empirical_oc)
cat("\n")


# ---- 5. Operating consequences: AOQ and financial impact ---------
# Average Outgoing Quality (AOQ): for accepted lots, the fraction
# of defective units that pass into the outgoing stream (rejected
# lots are assumed 100% screened/reworked, a standard SQC
# assumption for rectifying inspection).
#
# AOQ(p) = p * Pa(p) * (N - n) / N      [approx., per lot]

lots$AOQ_lot <- with(lots, p_true * (defectives_found <= c) * (N - n_used) / N)

cat("=== Average Outgoing Quality (AOQ) ===\n")
cat(sprintf("Mean AOQ across all lots: %.4f%% defective\n", 100 * mean(lots$AOQ_lot)))
cat(sprintf("Max AOQ observed (AOQL approx.): %.4f%% defective\n\n", 100 * max(lots$AOQ_lot)))

# Financial framing: cost of inspecting vs. cost of letting a bad
# lot through, using ProductionCost as a per-lot cost proxy.
lots$inspection_cost_per_lot <- lots$n_used * (lots$ProductionCost / lots$N)
total_inspection_cost <- sum(lots$inspection_cost_per_lot)
rejected_lots <- subset(lots, decision == "Reject")

cat("=== Financial Snapshot ===\n")
cat(sprintf("Total lots: %d | Rejected: %d (%.1f%%)\n",
            nrow(lots), nrow(rejected_lots), 100 * nrow(rejected_lots) / nrow(lots)))
cat(sprintf("Estimated total inspection cost (proxy, all lots): %.2f\n", total_inspection_cost))
cat(sprintf("Total production cost tied up in rejected lots:    %.2f\n\n",
            sum(rejected_lots$ProductionCost)))


# ---- 6. Plots ----------------------------------------------------

# 6a. Theoretical OC curve with AQL/LQL annotated
png(file.path(output_dir, "oc_curve_theoretical.png"), width = 900, height = 650, res = 120)
plot(oc_theory$p * 100, oc_theory$Pa, type = "l", lwd = 2.5, col = "#3A9F8C",
     xlab = "Lot Fraction Defective, p (%)", ylab = "Probability of Acceptance, Pa(p)",
     main = sprintf("Operating Characteristic Curve\nSingle Sampling Plan: n = %d, c = %d", n, c),
     ylim = c(0, 1))
abline(v = AQL * 100, col = "darkgreen", lty = 2)
abline(v = LQL * 100, col = "firebrick", lty = 2)
abline(h = 1 - alpha, col = "darkgreen", lty = 3)
abline(h = beta, col = "firebrick", lty = 3)
points(AQL * 100, Pa(n, c, AQL), pch = 19, col = "darkgreen")
points(LQL * 100, Pa(n, c, LQL), pch = 19, col = "firebrick")
legend("topright",
       legend = c(sprintf("AQL = %.1f%% (producer's risk %.0f%%)", AQL * 100, alpha * 100),
                  sprintf("LQL = %.1f%% (consumer's risk %.0f%%)", LQL * 100, beta * 100)),
       col = c("darkgreen", "firebrick"), lty = 2, bty = "n", cex = 0.85)
grid(col = "grey85")
dev.off()

# 6b. Theoretical vs empirical OC curve overlay
png(file.path(output_dir, "oc_curve_empirical_vs_theoretical.png"), width = 900, height = 650, res = 120)
plot(oc_theory$p * 100, oc_theory$Pa, type = "l", lwd = 2.5, col = "#3A9F8C",
     xlab = "Lot Fraction Defective, p (%)", ylab = "Probability of Acceptance, Pa(p)",
     main = "Theoretical OC Curve vs. Empirical Acceptance Rate\n(3,240 real production lots)",
     ylim = c(0, 1), xlim = c(0, 5.5))
points(empirical_oc$p_center * 100, empirical_oc$empirical_Pa,
       pch = 19, col = "#6B52F5", cex = 1.3)
lines(empirical_oc$p_center * 100, empirical_oc$empirical_Pa,
      col = "#6B52F5", lty = 2)
legend("topright", legend = c("Theoretical OC curve", "Empirical acceptance rate (binned)"),
       col = c("#3A9F8C", "#6B52F5"), lty = c(1, 2), pch = c(NA, 19), bty = "n", cex = 0.85)
grid(col = "grey85")
dev.off()

# 6c. Distribution of defect rates with AQL/LQL markers
png(file.path(output_dir, "defect_rate_distribution.png"), width = 900, height = 650, res = 120)
hist(lots$DefectRate, breaks = 40, col = "#A8E063", border = "white",
     xlab = "True Lot Defect Rate (%)", ylab = "Number of Lots",
     main = "Distribution of True Defect Rates Across Production Lots")
abline(v = AQL * 100, col = "darkgreen", lwd = 2, lty = 2)
abline(v = LQL * 100, col = "firebrick", lwd = 2, lty = 2)
legend("topright", legend = c("AQL (1.5%)", "LQL (6.5%)"),
       col = c("darkgreen", "firebrick"), lty = 2, lwd = 2, bty = "n")
dev.off()

# 6d. Accept/Reject decision by true defect rate (scatter)
png(file.path(output_dir, "decisions_scatter.png"), width = 900, height = 650, res = 120)
plot(lots$DefectRate, lots$ProductionVolume,
     col = ifelse(lots$decision == "Accept", "#56CC6E", "#ff5050"),
     pch = 16, cex = 0.6,
     xlab = "True Lot Defect Rate (%)", ylab = "Lot Size (Production Volume)",
     main = "Accept / Reject Decisions Across All Lots")
abline(v = AQL * 100, col = "darkgreen", lty = 2)
abline(v = LQL * 100, col = "firebrick", lty = 2)
legend("bottomright", legend = c("Accepted", "Rejected"),
       col = c("#56CC6E", "#ff5050"), pch = 16, bty = "o", bg = "white", cex = 0.9)
dev.off()

cat("Plots written to:", output_dir, "\n")


# ---- 7. Export summary table for the writeup ---------------------

summary_table <- data.frame(
  Metric = c("Sample size (n)", "Acceptance number (c)", "AQL (%)", "LQL (%)",
             "Producer's risk (alpha)", "Consumer's risk (beta)",
             "P(accept | AQL)", "P(accept | LQL)",
             "Indifference quality level (%)",
             "Total lots evaluated", "Lots accepted", "Lots rejected",
             "Empirical acceptance rate (%)", "Mean AOQ (%)"),
  Value = c(n, c, AQL * 100, LQL * 100, alpha, beta,
            round(Pa(n, c, AQL), 4), round(Pa(n, c, LQL), 4),
            round(p50 * 100, 3),
            nrow(lots), sum(lots$decision == "Accept"), sum(lots$decision == "Reject"),
            round(100 * mean(lots$decision == "Accept"), 2),
            round(100 * mean(lots$AOQ_lot), 4))
)

write.csv(summary_table, file.path(output_dir, "summary_table.csv"), row.names = FALSE)
write.csv(lots, file.path(output_dir, "lots_with_decisions.csv"), row.names = FALSE)

cat("\nSummary table and full decision log written to:", output_dir, "\n")
cat("Done.\n")
