# ============================================================
# QA: permutation (placebo) inference for the EU-side ATT.
# The EU panel has a single treated unit (British nationals), so the
# did multiplier-bootstrap CI understates uncertainty. This script
# runs randomisation inference: treat each control nationality as a
# placebo "treated" unit, re-estimate its ATT, and locate the real UK
# ATT in the placebo distribution. Reported two ways:
#   (1) raw count ATT, and
#   (2) scale-free ATT = ATT / pre-2016 mean (removes unit-size effects).
# Read-only; writes nothing except the log this is tee'd to.
# ============================================================

library(tidyverse)
library(did)
library(scales)

set.seed(20160623)
path_data_raw <- "data/"
path_figures  <- "figures/"

# Chapter figure theme / saver (mirrors dataviz1.R)
theme_chapter <- function(base = 11) {
  theme_classic(base_size = base) +
    theme(legend.position    = "none",
          axis.title.y       = element_blank(),
          axis.title.x       = element_text(size = base, colour = "grey30"),
          axis.text          = element_text(size = base * 0.8, colour = "black"),
          panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3),
          plot.margin        = margin(6, 12, 6, 6, "pt"))
}
save_fig <- function(plot, name, width, height) {
  ggsave(paste0(path_figures, name, ".pdf"),  plot, width = width, height = height, units = "in")
  ggsave(paste0(path_figures, name, ".jpeg"), plot, width = width, height = height,
         units = "in", dpi = 300)
  message("saved figure: ", name)
}

EU27plus <- c("AT","BE","BG","CY","CZ","DK","EE","FI","FR","DE",
              "EL","HU","HR","IE","IT","LV","LU","LT","MT","NL",
              "PL","PT","RO","SK","SI","ES","SE","CH","IS","NO")

dat <- read.csv(paste0(path_data_raw, "Eurostat_cit_data_2026-03-27.csv"),
                stringsAsFactors = FALSE)

d1_eu <- dat |>
  filter(geo %in% EU27plus) |>
  filter(age == "TOTAL", agedef == "COMPLET", unit == "NR", sex == "T") |>
  mutate(year = as.numeric(format(as.Date(TIME_PERIOD), "%Y"))) |>
  filter(year > 2007) |>
  select(geo, year, cit_acq = values, citizen)

# Panel: annual total acquisitions per nationality (31 units: 30 EU + UK)
panel <- d1_eu |>
  filter(citizen %in% EU27plus | citizen == "UK") |>
  group_by(citizen, year) |>
  summarise(total = as.numeric(sum(cit_acq, na.rm = TRUE)), .groups = "drop")

# Estimate the simple ATT treating `treated_unit` as treated in 2016,
# with `donors` as the never-treated control pool.
est_att <- function(treated_unit, donors) {
  d <- panel |>
    filter(citizen %in% c(treated_unit, donors)) |>
    mutate(treatment  = ifelse(citizen == treated_unit, 2016, 0),
           country_id = as.numeric(factor(citizen)))
  s <- aggte(att_gt(yname = "total", tname = "year", idname = "country_id",
                    gname = "treatment", data = d,
                    bstrap = FALSE, cband = FALSE), type = "simple")
  s$overall.att
}

pre_mean <- function(unit) {
  with(filter(panel, citizen == unit), mean(total[year < 2016]))
}

# ---- Actual UK estimate (donors = all 30 EU countries) ----
att_uk  <- est_att("UK", EU27plus)
norm_uk <- att_uk / pre_mean("UK")

# ---- Placebos: treat each EU country as the treated unit in turn, with the
# other 29 as donors (the actually-treated UK is excluded from the donor pool) ----
placebo <- tibble(unit = EU27plus, att = NA_real_, pre = NA_real_)
for (i in seq_along(EU27plus)) {
  u      <- EU27plus[i]
  donors <- setdiff(EU27plus, u)
  placebo$att[i] <- tryCatch(est_att(u, donors), error = function(e) NA_real_)
  placebo$pre[i] <- pre_mean(u)
}
placebo$norm <- placebo$att / placebo$pre

results <- bind_rows(
  tibble(unit = "UK (actual)", att = att_uk, pre = pre_mean("UK"), norm = norm_uk),
  placebo) |>
  arrange(desc(abs(att)))

cat("================ RAW COUNT ATT ================\n")
print(results |> mutate(across(c(att, pre, norm), \(x) round(x, 2))), n = 40)

rank_raw  <- sum(abs(results$att)  >= abs(att_uk),  na.rm = TRUE)
n_ok_raw  <- sum(!is.na(results$att))
cat(sprintf("\nUK raw-count ATT = %.0f\n", att_uk))
cat(sprintf("Rank by |ATT|: %d of %d  ->  permutation p = %.3f\n",
            rank_raw, n_ok_raw, rank_raw / n_ok_raw))

cat("\n============ SCALE-FREE ATT (ATT / pre-2016 mean) ============\n")
print(results |> arrange(desc(abs(norm))) |>
        mutate(across(c(att, pre, norm), \(x) round(x, 2))), n = 40)

rank_norm <- sum(abs(results$norm) >= abs(norm_uk), na.rm = TRUE)
n_ok_norm <- sum(!is.na(results$norm))
cat(sprintf("\nUK scale-free ATT = %.2f (x its pre-2016 mean of %.0f)\n",
            norm_uk, pre_mean("UK")))
cat(sprintf("Rank by |normalised ATT|: %d of %d  ->  permutation p = %.3f\n",
            rank_norm, n_ok_norm, rank_norm / n_ok_norm))

# ---- In-time placebo: fake 2012 referendum, pre-period only (2008-2015) ----
cat("\n================ IN-TIME PLACEBO (fake 2012) ================\n")
pre_panel <- panel |> filter(year < 2016) |>
  mutate(treatment  = ifelse(citizen == "UK", 2012, 0),
         country_id = as.numeric(factor(citizen)))
s_placebo <- aggte(att_gt(yname = "total", tname = "year", idname = "country_id",
                          gname = "treatment", data = pre_panel), type = "simple")
cat(sprintf("Fake-2012 ATT (2008-2015 only): %.0f  SE: %.0f  95%% CI: [%.0f, %.0f]\n",
            s_placebo$overall.att, s_placebo$overall.se,
            s_placebo$overall.att - 1.96 * s_placebo$overall.se,
            s_placebo$overall.att + 1.96 * s_placebo$overall.se))
cat("(should be small / cover zero if pre-trends are parallel)\n")

# ---- Figure A5: placebo ATT distribution, UK highlighted ----
plot_df <- results |>
  mutate(is_uk = unit == "UK (actual)",
         lab   = ifelse(is_uk, "British nationals (UK)", unit))

figA5 <- plot_df |>
  ggplot(aes(att, reorder(lab, att), fill = is_uk)) +
  geom_col(width = 0.72) +
  geom_vline(xintercept = 0, linewidth = 0.4, colour = "grey45") +
  scale_fill_manual(values = c(`FALSE` = "grey78", `TRUE` = "grey15")) +
  scale_x_continuous(labels = comma, expand = expansion(mult = c(0.03, 0.08))) +
  theme_chapter() +
  labs(x = "Estimated ATT (citizenship acquisitions)")

save_fig(figA5, "FigA5_permutation_EU", width = 7.8, height = 6.2)

cat("\n--- qa_eu_permutation.R complete ---\n")
