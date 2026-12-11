# ==============================================================================
# RLS Method 2 Cryptic Fish — Standalone GBR & Coral Sea SIMPER & CAP Analysis
# Protocol: v5 Standardization (Zero-Filled 2-Block RLS Effort Rule)
# Regions: GBR Inshore vs. GBR Offshore vs. Coral Sea (North, Central, South)
# Temporal Split: 2010–2017 vs. 2018–2026 | Repeat Sites: n_years >= 2
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(permute)
  library(patchwork)
})

# ------------------------------------------------------------------------------
# 0. Configuration & File Paths
# ------------------------------------------------------------------------------
INPUT_CSV  <- "ep_m2_cryptic_fish_all.csv"
OUTPUT_DIR <- "outputs_gbr_coralsea_simper_cap"
if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)

set.seed(42)

ORDER_9 <- c(
  "GBR Inshore – North", "GBR Inshore – Central", "GBR Inshore – South",
  "GBR Offshore – North", "GBR Offshore – Central", "GBR Offshore – South",
  "Coral Sea – North", "Coral Sea – Central", "Coral Sea – South"
)

REG_COLORS <- c(
  "GBR Inshore – North"    = "#F59E0B",
  "GBR Inshore – Central"  = "#D97706",
  "GBR Inshore – South"    = "#92400E",
  "GBR Offshore – North"   = "#38BDF8",
  "GBR Offshore – Central" = "#0284C7",
  "GBR Offshore – South"   = "#1E3A8A",
  "Coral Sea – North"      = "#2DD4BF",
  "Coral Sea – Central"    = "#0D9488",
  "Coral Sea – South"      = "#115E59"
)

# ------------------------------------------------------------------------------
# 1. Load Data & Apply v5 Standardization Protocol
# ------------------------------------------------------------------------------
cat("1. Loading", INPUT_CSV, "and applying v5 Zero-Filled 2-Block RLS Effort Rule...\n")
raw_df <- read_csv(INPUT_CSV, show_col_types = FALSE) %>%
  mutate(
    survey_date_parsed = as.Date(survey_date, format = "%d/%m/%Y"),
    year = as.integer(format(survey_date_parsed, "%Y"))
  )

# All distinct surveys (retaining "No species found" surveys as 0)
surveys_meta <- raw_df %>%
  group_by(survey_id) %>%
  summarise(
    country    = first(country),
    area       = first(area),
    ecoregion  = first(ecoregion),
    realm      = first(realm),
    location   = first(location),
    site_code  = first(site_code),
    site_name  = first(site_name),
    latitude   = first(latitude),
    longitude  = first(longitude),
    year       = first(year),
    depth      = first(depth),
    program    = first(program),
    obs_blocks = n_distinct(block),
    .groups    = "drop"
  ) %>%
  mutate(
    n_blocks = if_else(program == "RLS", 2L, obs_blocks)
  )

# Compute n_years_total across full dataset per site_code
site_nyears <- surveys_meta %>%
  distinct(site_code, year) %>%
  count(site_code, name = "n_years_total")

# Map GBR Inshore, GBR Offshore & Coral Sea regions
region_lookup <- tribble(
  ~location,               ~system,        ~sector,   ~region,
  "QLD inshore - North",   "GBR Inshore",  "North",   "GBR Inshore – North",
  "QLD inshore - Central", "GBR Inshore",  "Central", "GBR Inshore – Central",
  "QLD inshore - South",   "GBR Inshore",  "South",   "GBR Inshore – South",
  "Keppels",               "GBR Inshore",  "South",   "GBR Inshore – South",
  "GBR - North",           "GBR Offshore", "North",   "GBR Offshore – North",
  "GBR - Central",         "GBR Offshore", "Central", "GBR Offshore – Central",
  "GBR - South",           "GBR Offshore", "South",   "GBR Offshore – South",
  "Capricorn-Bunker",      "GBR Offshore", "South",   "GBR Offshore – South",
  "Coral Sea - Far North", "Coral Sea",    "North",   "Coral Sea – North",
  "Coral Sea - North",     "Coral Sea",    "North",   "Coral Sea – North",
  "Coral Sea - Central",   "Coral Sea",    "Central", "Coral Sea – Central",
  "Coral Sea - South",     "Coral Sea",    "South",   "Coral Sea – South"
)

# Filter to repeat sites (n_years_total >= 2) in GBR & Coral Sea
rep_surveys <- surveys_meta %>%
  inner_join(region_lookup, by = "location") %>%
  left_join(site_nyears, by = "site_code") %>%
  filter(n_years_total >= 2) %>%
  mutate(
    region = factor(region, levels = ORDER_9),
    period = if_else(year <= 2017, "2010–2017", "2018–2026")
  )

rep_site_years <- rep_surveys %>%
  group_by(system, sector, region, location, site_code, site_name, year, period, n_years_total) %>%
  summarise(
    latitude  = mean(latitude, na.rm = TRUE),
    longitude = mean(longitude, na.rm = TRUE),
    depth     = mean(depth, na.rm = TRUE),
    n_surveys = n_distinct(survey_id),
    .groups   = "drop"
  ) %>%
  mutate(sy_id = paste(site_code, year, sep = "_"))

cat(sprintf("   Retained %d repeat site-years across %d repeat sites.\n",
            nrow(rep_site_years), n_distinct(rep_site_years$site_code)))

# ------------------------------------------------------------------------------
# 2. Build Zero-Filled Species Matrices: Site-Year & Paired Site-Period
# ------------------------------------------------------------------------------
valid_fish_rep <- raw_df %>%
  filter(survey_id %in% rep_surveys$survey_id, species_name != "No species found")

# Transect species density per 100 m2: sum(total) * (2 / n_blocks)
srv_sp <- valid_fish_rep %>%
  group_by(survey_id, species_name) %>%
  summarise(raw_total = sum(total, na.rm = TRUE), .groups = "drop") %>%
  inner_join(rep_surveys %>% select(survey_id, site_code, year, period, n_blocks), by = "survey_id") %>%
  mutate(abund_100m2 = raw_total * (2.0 / n_blocks))

# Rollup to Site-Year (zero-filling absent species across n_surveys)
sy_sp <- srv_sp %>%
  group_by(site_code, year, species_name) %>%
  summarise(sum_abund_100m2 = sum(abund_100m2), .groups = "drop") %>%
  inner_join(rep_site_years %>% select(site_code, year, sy_id, n_surveys), by = c("site_code", "year")) %>%
  mutate(
    density_100m2 = sum_abund_100m2 / n_surveys,
    ln_density    = log1p(density_100m2)
  )

# Wide Site-Year x Species matrix of ln(x + 1) densities
sp_wide_sy <- sy_sp %>%
  select(sy_id, species_name, ln_density) %>%
  pivot_wider(names_from = species_name, values_from = ln_density, values_fill = 0.0)

# Align with rep_site_years & exclude zero-fish site-years (Bray-Curtis undefined)
meta_sy_full <- rep_site_years %>%
  left_join(sp_wide_sy, by = "sy_id")

sp_cols <- setdiff(names(sp_wide_sy), "sy_id")
meta_sy_full[sp_cols] <- lapply(meta_sy_full[sp_cols], function(x) replace_na(x, 0.0))

row_sums_sy <- rowSums(meta_sy_full[, sp_cols])
cat(sprintf("   Excluding %d zero-fish site-years where Bray-Curtis is undefined.\n", sum(row_sums_sy == 0)))

meta_valid <- meta_sy_full[row_sums_sy > 0, ]
Y_sy_ln    <- as.matrix(meta_valid[, sp_cols])
rownames(Y_sy_ln) <- meta_valid$sy_id

# Strictly Paired Sites (surveyed in BOTH 2010–2017 and 2018–2026; n = 278)
paired_codes <- rep_site_years %>%
  distinct(site_code, period) %>%
  count(site_code) %>%
  filter(n == 2) %>%
  pull(site_code) %>%
  sort()

cat(sprintf("   Strictly paired sites surveyed in BOTH 2010–2017 & 2018–2026: %d sites.\n",
            length(paired_codes)))

# Site-Period rollup for paired sites (zero-filled across surveyed years within each period)
ny_per <- rep_site_years %>%
  filter(site_code %in% paired_codes) %>%
  group_by(system, sector, region, site_code, site_name, period) %>%
  summarise(n_yrs_per = n_distinct(year), .groups = "drop") %>%
  mutate(sp_id = paste(site_code, period, sep = "__"))

sp_per_long <- sy_sp %>%
  filter(site_code %in% paired_codes) %>%
  inner_join(rep_site_years %>% select(site_code, year, period), by = c("site_code", "year")) %>%
  group_by(site_code, period, species_name) %>%
  summarise(sum_dens = sum(density_100m2), .groups = "drop") %>%
  inner_join(ny_per %>% select(site_code, period, sp_id, n_yrs_per), by = c("site_code", "period")) %>%
  mutate(
    mean_dens_100m2 = sum_dens / n_yrs_per,
    ln_dens         = log1p(mean_dens_100m2)
  )

wide_per_ln <- ny_per %>%
  left_join(
    sp_per_long %>% select(sp_id, species_name, ln_dens) %>%
      pivot_wider(names_from = species_name, values_from = ln_dens, values_fill = 0.0),
    by = "sp_id"
  )
wide_per_raw <- ny_per %>%
  left_join(
    sp_per_long %>% select(sp_id, species_name, mean_dens_100m2) %>%
      pivot_wider(names_from = species_name, values_from = mean_dens_100m2, values_fill = 0.0),
    by = "sp_id"
  )

per_sp_cols <- intersect(sp_cols, names(wide_per_ln))
wide_per_ln[per_sp_cols]  <- lapply(wide_per_ln[per_sp_cols], function(x) replace_na(x, 0.0))
wide_per_raw[per_sp_cols] <- lapply(wide_per_raw[per_sp_cols], function(x) replace_na(x, 0.0))

# ------------------------------------------------------------------------------
# 3. Full Spatial-Temporal CAP (vegan::capscale) & Partial Site-Conditioned CAP
# ------------------------------------------------------------------------------
cat("2. Running Full Spatial-Temporal CAP (Y ~ region * period) via vegan::capscale...\n")
meta_valid <- meta_valid %>%
  mutate(
    region_period = factor(paste(region, period, sep = " | ")),
    is_2018_2026  = as.numeric(period == "2018–2026")
  )

cap_full <- capscale(Y_sy_ln ~ region * period, data = meta_valid, distance = "bray")
anova_full <- anova.cca(cap_full, permutations = 999)
print(anova_full)

# Extract site WA scores & species correlation vectors
wa_full <- scores(cap_full, display = "sites", choices = 1:3, scaling = 1)
meta_valid <- bind_cols(meta_valid, as_tibble(wa_full))

cat("3. Running Partial (Site-Conditioned) Temporal CAP (Condition(site_code))...\n")
# Design matrix for region-specific 2018-2026 shift conditioned on site_code
X_reg_p2 <- model.matrix(~ 0 + region:is_2018_2026, data = meta_valid)
colnames(X_reg_p2) <- paste0("P2_", ORDER_9)

cap_partial <- capscale(Y_sy_ln ~ X_reg_p2 + Condition(site_code),
                        data = meta_valid, distance = "bray")

# Block-restricted permutation test (permuting years strictly WITHIN site_code)
ctrl_within <- how(nperm = 999, blocks = meta_valid$site_code)
anova_partial <- anova.cca(cap_partial, permutations = ctrl_within)
print(anova_partial)

wa_partial <- scores(cap_partial, display = "sites", choices = 1:3, scaling = 1)
colnames(wa_partial) <- c("pCAP1", "pCAP2", "pCAP3")
meta_valid <- bind_cols(meta_valid, as_tibble(wa_partial))

# Site-demeaned species correlation vectors for Partial Temporal CAP
Y_demeaned <- apply(Y_sy_ln, 2, function(col) {
  col - ave(col, meta_valid$site_code, FUN = mean)
})

partial_sp_corrs <- tibble(
  species_name = colnames(Y_demeaned),
  r_pCAP1      = as.numeric(cor(Y_demeaned, meta_valid$pCAP1)),
  r_pCAP2      = as.numeric(cor(Y_demeaned, meta_valid$pCAP2)),
  r_pCAP3      = as.numeric(cor(Y_demeaned, meta_valid$pCAP3)),
  freq_sy      = colMeans(Y_sy_ln > 0),
  mean_ln      = colMeans(Y_sy_ln)
) %>%
  replace_na(list(r_pCAP1 = 0, r_pCAP2 = 0, r_pCAP3 = 0)) %>%
  mutate(vec_len_12 = sqrt(r_pCAP1^2 + r_pCAP2^2)) %>%
  arrange(desc(vec_len_12))

write_csv(partial_sp_corrs, file.path(OUTPUT_DIR, "partial_temporal_cap_species_vectors.csv"))

# Plot Partial Temporal CAP trajectories across paired sites
paired_p_cent <- meta_valid %>%
  filter(site_code %in% paired_codes) %>%
  group_by(region, period) %>%
  summarise(
    pCAP1 = mean(pCAP1),
    pCAP2 = mean(pCAP2),
    .groups = "drop"
  ) %>%
  pivot_wider(names_from = period, values_from = c(pCAP1, pCAP2))

p_pcap <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey75") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey75") +
  geom_point(data = meta_valid, aes(x = pCAP1, y = pCAP2, color = region, shape = period),
             alpha = 0.25, size = 1.8) +
  geom_segment(
    data = paired_p_cent,
    aes(x = `pCAP1_2010–2017`, y = `pCAP2_2010–2017`,
        xend = `pCAP1_2018–2026`, yend = `pCAP2_2018–2026`, color = region),
    arrow = arrow(length = unit(0.24, "cm"), type = "closed"), linewidth = 1.1
  ) +
  geom_point(
    data = paired_p_cent,
    aes(x = `pCAP1_2010–2017`, y = `pCAP2_2010–2017`, color = region),
    shape = 22, fill = "white", size = 3.2, stroke = 1.1
  ) +
  geom_point(
    data = paired_p_cent,
    aes(x = `pCAP1_2018–2026`, y = `pCAP2_2018–2026`, fill = region),
    shape = 21, color = "black", size = 3.8, stroke = 0.8
  ) +
  scale_color_manual(values = REG_COLORS) +
  scale_fill_manual(values = REG_COLORS) +
  labs(
    title = "Partial (Site-Conditioned) Temporal CAP: 2010–2017 -> 2018–2026",
    subtitle = "Bray-Curtis on ln(x + 1) density | Condition(site_code) with block-restricted permutations",
    x = "Partial CAP1", y = "Partial CAP2"
  ) +
  theme_classic(base_size = 11)

ggsave(file.path(OUTPUT_DIR, "partial_temporal_cap_trajectories.png"),
       p_pcap, width = 9.5, height = 7.2, dpi = 300)

# ------------------------------------------------------------------------------
# 4. SIMPER Analysis (Standard vegan::simper + Paired Within-Site SIMPER)
# ------------------------------------------------------------------------------
cat("4. Running Standard vegan::simper and Paired Within-Site Bray-Curtis SIMPER...\n")

run_dual_simper <- function(df_ln, df_raw, sp_names, subset_label) {
  # Ensure exact site alignment between 2010-2017 and 2018-2026
  p1_ln  <- df_ln %>% filter(period == "2010–2017") %>% arrange(site_code)
  p2_ln  <- df_ln %>% filter(period == "2018–2026") %>% arrange(site_code)
  p1_raw <- df_raw %>% filter(period == "2010–2017") %>% arrange(site_code)
  p2_raw <- df_raw %>% filter(period == "2018–2026") %>% arrange(site_code)
  stopifnot(identical(p1_ln$site_code, p2_ln$site_code))

  Y1 <- as.matrix(p1_ln[, sp_names])
  Y2 <- as.matrix(p2_ln[, sp_names])
  R1 <- as.matrix(p1_raw[, sp_names])
  R2 <- as.matrix(p2_raw[, sp_names])

  # (A) Standard vegan::simper between periods
  comb_Y   <- rbind(Y1, Y2)
  comb_grp <- factor(c(rep("2010–2017", nrow(Y1)), rep("2018–2026", nrow(Y2))))
  sim_obj  <- vegan::simper(comb_Y, group = comb_grp, permutations = 0)
  sim_sum  <- summary(sim_obj)[[1]] %>%
    rownames_to_column("species_name") %>%
    as_tibble()

  overall_between_bc <- sum(sim_sum$average)

  # (B) Paired Within-Site Bray-Curtis decomposition (site i in 2010-17 vs site i in 2018-26)
  denom_within  <- rowSums(Y1) + rowSums(Y2)
  contrib_mat   <- abs(Y2 - Y1) / denom_within
  within_avg    <- colMeans(contrib_mat)
  within_sd     <- apply(contrib_mat, 2, sd)
  overall_within_bc <- sum(within_avg)

  # Paired Wilcoxon signed-rank p-values per species
  wilcox_p <- sapply(seq_along(sp_names), function(k) {
    dk <- Y2[, k] - Y1[, k]
    if (all(dk == 0)) return(1.0)
    suppressWarnings(wilcox.test(dk, exact = FALSE)$p.value)
  })

  within_tbl <- tibble(
    species_name       = sp_names,
    within_bc_contrib  = within_avg,
    within_pct_contrib = 100 * within_avg / overall_within_bc,
    within_ratio       = if_else(within_sd > 1e-12, within_avg / within_sd, 0),
    ln_2010_17         = colMeans(Y1),
    ln_2018_26         = colMeans(Y2),
    delta_ln           = colMeans(Y2 - Y1),
    dens_2010_17       = colMeans(R1),
    dens_2018_26       = colMeans(R2),
    delta_dens         = colMeans(R2 - R1),
    wilcoxon_p         = wilcox_p
  )

  out <- sim_sum %>%
    transmute(
      subset             = subset_label,
      n_paired_sites     = nrow(Y1),
      between_period_bc  = overall_between_bc,
      within_site_bc     = overall_within_bc,
      species_name       = species_name,
      simper_avg_contrib = average,
      simper_sd          = sd,
      simper_ratio       = ratio,
      simper_pct_contrib = 100 * average / overall_between_bc,
      simper_cum_pct     = 100 * cumsum
    ) %>%
    left_join(within_tbl, by = "species_name") %>%
    arrange(desc(simper_pct_contrib))

  return(out)
}

simper_subsets <- list(
  "All_Paired_Sites"       = wide_per_ln$site_code %in% paired_codes,
  "GBR_Offshore_North"     = wide_per_ln$region == "GBR Offshore – North",
  "GBR_Offshore_Central"   = wide_per_ln$region == "GBR Offshore – Central",
  "GBR_Offshore_South"     = wide_per_ln$region == "GBR Offshore – South",
  "GBR_Inshore_All"        = wide_per_ln$system == "GBR Inshore",
  "GBR_Offshore_All"       = wide_per_ln$system == "GBR Offshore",
  "Coral_Sea_All"          = wide_per_ln$system == "Coral Sea"
)

all_simper_results <- map_dfr(names(simper_subsets), function(lbl) {
  idx <- simper_subsets[[lbl]]
  run_dual_simper(wide_per_ln[idx, ], wide_per_raw[idx, ], per_sp_cols, lbl)
})

write_csv(all_simper_results, file.path(OUTPUT_DIR, "simper_2010_17_vs_2018_26_all_subsets.csv"))

# Plot Top 10 SIMPER Bar Chart (GBR Offshore North, GBR Inshore, Coral Sea)
plot_simper_panel <- function(sub_lbl, panel_title) {
  top10 <- all_simper_results %>%
    filter(subset == sub_lbl) %>%
    slice_head(n = 10) %>%
    mutate(
      species_label = factor(species_name, levels = rev(species_name)),
      direction     = if_else(delta_ln >= 0, "Increase (Δln >= 0)", "Decline (Δln < 0)"),
      sig_star      = case_when(
        wilcoxon_p < 0.001 ~ "***",
        wilcoxon_p < 0.01  ~ "**",
        wilcoxon_p < 0.05  ~ "*",
        TRUE               ~ ""
      ),
      annot_txt     = sprintf("Δln=%+.2f%s", delta_ln, sig_star)
    )

  ggplot(top10, aes(y = species_label)) +
    geom_col(aes(x = simper_pct_contrib, fill = direction),
             width = 0.65, color = "#1E293B", linewidth = 0.35, alpha = 0.88) +
    geom_point(aes(x = within_pct_contrib), shape = 23, size = 2.8,
               fill = "white", color = "#0F172A", stroke = 0.9) +
    geom_text(aes(x = pmax(simper_pct_contrib, within_pct_contrib) + 0.25,
                  label = annot_txt, color = direction),
              hjust = 0, size = 3.1, fontface = "bold") +
    scale_fill_manual(values = c("Increase (Δln >= 0)" = "#0D9488", "Decline (Δln < 0)" = "#DC2626")) +
    scale_color_manual(values = c("Increase (Δln >= 0)" = "#0F766E", "Decline (Δln < 0)" = "#B91C1C")) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.38))) +
    labs(title = panel_title, x = "SIMPER % Contribution to Bray-Curtis", y = NULL) +
    theme_classic(base_size = 10.5) +
    theme(
      axis.text.y = element_text(face = "bold.italic"),
      legend.position = "bottom",
      plot.title = element_text(face = "bold", size = 10.5)
    )
}

p_s1 <- plot_simper_panel("GBR_Offshore_North", "A. GBR Offshore – North (n = 29 paired)")
p_s2 <- plot_simper_panel("GBR_Inshore_All",    "B. GBR Inshore (n = 50 paired)")
p_s3 <- plot_simper_panel("Coral_Sea_All",      "C. Coral Sea (n = 148 paired)")

p_simper_comb <- (p_s1 | p_s2 | p_s3) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(file.path(OUTPUT_DIR, "simper_top10_2010_17_vs_2018_26.png"),
       p_simper_comb, width = 16.5, height = 6.2, dpi = 300)

# ------------------------------------------------------------------------------
# 5. Between-Region & Cross-System Spatial SIMPER (n = 370 Repeat Site-Means)
# ------------------------------------------------------------------------------
cat("5. Running Between-Region (36 pairs) & Cross-System (3 pairs) Spatial SIMPER...\n")

# Roll up to Site-Mean across surveyed years per repeat site (1 row per site_code,
# zero-filling absent species across n_years_total, then log1p) to prevent
# multi-year repeat pseudoreplication in spatial comparisons.
site_meta_370 <- rep_site_years %>%
  group_by(system, sector, region, site_code, site_name) %>%
  summarise(
    latitude      = mean(latitude, na.rm = TRUE),
    longitude     = mean(longitude, na.rm = TRUE),
    n_years_total = n_distinct(year),
    .groups       = "drop"
  ) %>%
  arrange(site_code)

site_sp_long <- sy_sp %>%
  group_by(site_code, species_name) %>%
  summarise(sum_sy_dens = sum(density_100m2), .groups = "drop") %>%
  inner_join(site_meta_370 %>% select(site_code, n_years_total), by = "site_code") %>%
  mutate(
    site_mean_dens_100m2 = sum_sy_dens / n_years_total,
    site_ln_dens         = log1p(site_mean_dens_100m2)
  )

wide_site_ln <- site_meta_370 %>%
  left_join(
    site_sp_long %>% select(site_code, species_name, site_ln_dens) %>%
      pivot_wider(names_from = species_name, values_from = site_ln_dens, values_fill = 0.0),
    by = "site_code"
  )

wide_site_raw <- site_meta_370 %>%
  left_join(
    site_sp_long %>% select(site_code, species_name, site_mean_dens_100m2) %>%
      pivot_wider(names_from = species_name, values_from = site_mean_dens_100m2, values_fill = 0.0),
    by = "site_code"
  )

site_sp_cols <- intersect(sp_cols, names(wide_site_ln))
wide_site_ln[site_sp_cols]  <- lapply(wide_site_ln[site_sp_cols], function(x) replace_na(x, 0.0))
wide_site_raw[site_sp_cols] <- lapply(wide_site_raw[site_sp_cols], function(x) replace_na(x, 0.0))

# Exclude any zero-fish sites if present (0 across the 370 repeat site-means)
nonzero_sites <- rowSums(wide_site_ln[, site_sp_cols]) > 0
wide_site_ln  <- wide_site_ln[nonzero_sites, ]
wide_site_raw <- wide_site_raw[nonzero_sites, ]

Y_site_ln  <- as.matrix(wide_site_ln[, site_sp_cols])
Y_site_raw <- as.matrix(wide_site_raw[, site_sp_cols])
rownames(Y_site_ln) <- wide_site_ln$site_code

# Helper to extract tidy pairwise vegan::simper table + Mann-Whitney U p-values & raw densities
extract_spatial_simper <- function(Y_ln, Y_raw, grp_vec, sp_names, level_type) {
  grp_fac  <- factor(grp_vec)
  sim_sp   <- vegan::simper(Y_ln, group = grp_fac, permutations = 0)
  sim_list <- summary(sim_sp)

  map_dfr(names(sim_list), function(pair_name) {
    # vegan names contrasts "GroupA_GroupB"
    # Match exact factor levels safely even if level names contain underscores/spaces
    lvls <- levels(grp_fac)
    matched_pair <- NULL
    for (gA in lvls) {
      prefix <- paste0(gA, "_")
      if (startsWith(pair_name, prefix)) {
        gB <- substring(pair_name, nchar(prefix) + 1)
        if (gB %in% lvls) {
          matched_pair <- c(gA, gB)
          break
        }
      }
    }
    gA <- matched_pair[1]
    gB <- matched_pair[2]
    idxA <- which(grp_fac == gA)
    idxB <- which(grp_fac == gB)

    tbl_pair <- sim_list[[pair_name]] %>%
      rownames_to_column("species_name") %>%
      as_tibble()

    overall_bc <- sum(tbl_pair$average)

    # Non-parametric Mann-Whitney U p-value per species between Group A & Group B sites
    mwu_p <- sapply(tbl_pair$species_name, function(sp) {
      vA <- Y_ln[idxA, sp]
      vB <- Y_ln[idxB, sp]
      if (all(vA == 0) && all(vB == 0)) return(1.0)
      suppressWarnings(wilcox.test(vA, vB, exact = FALSE)$p.value)
    })

    raw_mean_A <- colMeans(Y_raw[idxA, tbl_pair$species_name, drop = FALSE])
    raw_mean_B <- colMeans(Y_raw[idxB, tbl_pair$species_name, drop = FALSE])
    ln_mean_A  <- colMeans(Y_ln[idxA, tbl_pair$species_name, drop = FALSE])
    ln_mean_B  <- colMeans(Y_ln[idxB, tbl_pair$species_name, drop = FALSE])

    tbl_pair %>%
      transmute(
        comparison_level   = level_type,
        contrast           = paste(gA, "vs.", gB),
        group_A            = gA,
        group_B            = gB,
        n_sites_A          = length(idxA),
        n_sites_B          = length(idxB),
        overall_bray_curtis = overall_bc,
        species_name       = species_name,
        simper_avg_contrib = average,
        simper_sd          = sd,
        simper_ratio       = ratio,
        simper_pct_contrib = 100 * average / overall_bc,
        simper_cum_pct     = 100 * cumsum,
        ln_group_A         = as.numeric(ln_mean_A),
        ln_group_B         = as.numeric(ln_mean_B),
        diff_ln_A_minus_B  = as.numeric(ln_mean_A - ln_mean_B),
        dens_group_A       = as.numeric(raw_mean_A),
        dens_group_B       = as.numeric(raw_mean_B),
        mwu_p              = mwu_p
      ) %>%
      arrange(desc(simper_pct_contrib))
  })
}

# (A) All 36 Pairwise Between-Region Spatial SIMPER Contrasts (9 Regions)
spatial_simper_regions <- extract_spatial_simper(
  Y_site_ln, Y_site_raw, wide_site_ln$region, site_sp_cols, "Between_9_Regions"
)
write_csv(spatial_simper_regions,
          file.path(OUTPUT_DIR, "spatial_simper_between_9regions_all36pairs.csv"))

# Save clean 9x9 Pairwise Regional Bray-Curtis Matrix CSV
bc_9x9_df <- spatial_simper_regions %>%
  distinct(group_A, group_B, overall_bray_curtis) %>%
  bind_rows(
    spatial_simper_regions %>%
      distinct(group_A, group_B, overall_bray_curtis) %>%
      rename(tmp = group_A) %>%
      rename(group_A = group_B, group_B = tmp)
  ) %>%
  bind_rows(tibble(group_A = ORDER_9, group_B = ORDER_9, overall_bray_curtis = 0.0)) %>%
  mutate(
    group_A = factor(group_A, levels = ORDER_9),
    group_B = factor(group_B, levels = ORDER_9),
    bc_pct  = round(100 * overall_bray_curtis, 2)
  ) %>%
  arrange(group_A, group_B)

bc_9x9_wide <- bc_9x9_df %>%
  select(region = group_A, group_B, bc_pct) %>%
  pivot_wider(names_from = group_B, values_from = bc_pct)

write_csv(bc_9x9_wide, file.path(OUTPUT_DIR, "spatial_simper_9x9_bray_curtis_matrix.csv"))

# (B) Cross-System Spatial SIMPER Contrasts (GBR Offshore vs GBR Inshore vs Coral Sea)
spatial_simper_systems <- extract_spatial_simper(
  Y_site_ln, Y_site_raw,
  factor(wide_site_ln$system, levels = c("GBR Offshore", "GBR Inshore", "Coral Sea")),
  site_sp_cols, "Between_3_Systems"
)
write_csv(spatial_simper_systems,
          file.path(OUTPUT_DIR, "spatial_simper_between_3systems.csv"))

# Plot Spatial SIMPER Summary Figure (9x9 Dissimilarity Heatmap + Cross-Shelf & Oceanic Bars)
p_hm <- ggplot(filter(bc_9x9_df, group_A != group_B),
               aes(x = group_B, y = fct_rev(group_A), fill = bc_pct)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.1f%%", bc_pct),
                color = if_else(bc_pct >= 88, "white", "#0F172A")),
            size = 3.1, fontface = "bold") +
  scale_fill_distiller(palette = "YlGnBu", direction = 1, limits = c(72, 97),
                       name = "Mean BC (%)") +
  scale_color_identity() +
  labs(
    title = "A. Pairwise Between-Region Spatial SIMPER Dissimilarity (%)",
    subtitle = "Bray-Curtis on zero-filled site-mean ln(x + 1) densities (n = 370 repeat sites)",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 10.5) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1, face = "bold"),
    axis.text.y = element_text(face = "bold"),
    plot.title  = element_text(face = "bold", size = 11)
  )

plot_spatial_contrast_bars <- function(df_sub, gA_lbl, gB_lbl, col_A, col_B, panel_title) {
  top10 <- df_sub %>%
    slice_head(n = 10) %>%
    mutate(
      species_label = factor(species_name, levels = rev(species_name)),
      higher_grp    = if_else(diff_ln_A_minus_B >= 0,
                              paste("Higher in", gA_lbl), paste("Higher in", gB_lbl)),
      sig_star      = case_when(
        mwu_p < 0.001 ~ "***",
        mwu_p < 0.01  ~ "**",
        mwu_p < 0.05  ~ "*",
        TRUE          ~ ""
      ),
      annot_txt     = sprintf("Δln=%+.2f%s", diff_ln_A_minus_B, sig_star)
    )

  pal_vals <- setNames(c(col_A, col_B),
                       c(paste("Higher in", gA_lbl), paste("Higher in", gB_lbl)))

  ggplot(top10, aes(y = species_label)) +
    geom_col(aes(x = simper_pct_contrib, fill = higher_grp),
             width = 0.65, color = "#1E293B", linewidth = 0.35, alpha = 0.88) +
    geom_text(aes(x = simper_pct_contrib + 0.18, label = annot_txt, color = higher_grp),
              hjust = 0, size = 3.0, fontface = "bold") +
    scale_fill_manual(values = pal_vals, name = NULL) +
    scale_color_manual(values = pal_vals, guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.36))) +
    labs(title = panel_title, x = "Spatial SIMPER % Contribution", y = NULL) +
    theme_classic(base_size = 10) +
    theme(
      axis.text.y     = element_text(face = "bold.italic"),
      legend.position = "bottom",
      plot.title      = element_text(face = "bold", size = 10.2)
    )
}

sub_off_in <- spatial_simper_systems %>%
  filter(group_A == "GBR Offshore", group_B == "GBR Inshore")
sub_off_cs <- spatial_simper_systems %>%
  filter(group_A == "GBR Offshore", group_B == "Coral Sea")

p_sp_b <- plot_spatial_contrast_bars(
  sub_off_in, "GBR Offshore", "GBR Inshore", "#0284C7", "#D97706",
  sprintf("B. Cross-Shelf: GBR Offshore vs. Inshore (BC = %.1f%%)",
          100 * first(sub_off_in$overall_bray_curtis))
)
p_sp_c <- plot_spatial_contrast_bars(
  sub_off_cs, "GBR Offshore", "Coral Sea", "#0284C7", "#0D9488",
  sprintf("C. Shelf vs. Oceanic: GBR Offshore vs. Coral Sea (BC = %.1f%%)",
          100 * first(sub_off_cs$overall_bray_curtis))
)

p_spatial_simper <- (p_hm | (p_sp_b / p_sp_c)) +
  plot_layout(widths = c(1.15, 1))

ggsave(file.path(OUTPUT_DIR, "spatial_simper_between_regions_summary.png"),
       p_spatial_simper, width = 17.5, height = 9.8, dpi = 300)

cat("Done! All Temporal SIMPER, Between-Region Spatial SIMPER & Partial CAP outputs saved to:", OUTPUT_DIR, "\n")
