# Prospective58: observed complete-success rates by fixed probability stratum
# Method: two-sided 95% Wilson score intervals, without continuity correction.
# Uses only the observed counts printed in the supplied figure.
# No model fitting, training bootstrap, or threshold selection is performed.
# Run in RStudio: source(file.choose(), encoding = "UTF-8")

pa_wilson_ci <- function(x, n, conf.level = 0.95) {
  stopifnot(
    is.numeric(x), is.numeric(n), length(x) == length(n),
    all(is.finite(x)), all(is.finite(n)),
    all(n > 0), all(x >= 0), all(x <= n),
    all(x == floor(x)), all(n == floor(n)),
    length(conf.level) == 1L, is.finite(conf.level),
    conf.level > 0, conf.level < 1
  )
  p <- x / n
  z <- stats::qnorm(1 - (1 - conf.level) / 2)
  denominator <- 1 + z^2 / n
  centre <- (p + z^2 / (2 * n)) / denominator
  half_width <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / denominator
  data.frame(
    Rate = p,
    Lower = pmax(0, centre - half_width),
    Upper = pmin(1, centre + half_width)
  )
}

pa_stratum_ci <- data.frame(
  Stratum = c("Low", "Intermediate", "High"),
  ProbabilityRange = c("<0.38", "0.38\u2013<0.65", "\u22650.65"),
  CompleteSuccess = c(1L, 9L, 18L),
  N = c(21L, 14L, 23L),
  stringsAsFactors = FALSE
)

pa_stratum_ci <- cbind(
  pa_stratum_ci,
  pa_wilson_ci(pa_stratum_ci$CompleteSuccess, pa_stratum_ci$N)
)

pa_stratum_ci$RateWith95CI <- with(
  pa_stratum_ci,
  sprintf("%.1f%% (95%% CI %.1f\u2013%.1f%%)",
          100 * Rate, 100 * Lower, 100 * Upper)
)

# Labels ready to insert into the RIGHT side of the existing figure.
# Access with pa_stratum_labels[["High"]], [["Intermediate"]], or [["Low"]].
pa_stratum_labels <- setNames(
  with(
    pa_stratum_ci,
    sprintf("%s\n%s\nYes %d/%d (%.1f%%)\n95%% CI %.1f\u2013%.1f%%",
            Stratum, ProbabilityRange, CompleteSuccess, N,
            100 * Rate, 100 * Lower, 100 * Upper)
  ),
  pa_stratum_ci$Stratum
)

print(
  pa_stratum_ci[c("Stratum", "ProbabilityRange", "CompleteSuccess",
                   "N", "RateWith95CI")],
  row.names = FALSE
)

cat("\nFigure labels, from top to bottom:\n\n")
for (stratum in c("High", "Intermediate", "Low")) {
  cat(pa_stratum_labels[[stratum]], "\n\n", sep = "")
}

# These confidence intervals quantify sampling uncertainty in the OBSERVED
# stratum-specific success rates in Prospective58, conditional on the frozen model
# and the fixed stratum boundaries. They differ from the per-patient 95%
# uncertainty intervals derived from the 2000 bootstrap training models.
# Each interval is pointwise; the three intervals are not simultaneous intervals.
