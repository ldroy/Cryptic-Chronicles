# ==============================================================================
# RLS Method 2 Cryptic Fish — Standalone GBR & Coral Sea Spatial Mapping Script
# Protocol: v5 Standardization (Zero-Filled 2-Block RLS Effort Rule)
# Produces 5 Publication Maps (300 dpi):
#   1. Regional Overview & Cross-Shelf Insets (9 Shelf x Latitude Regions)
#   2. Abundance Map 1: Significant Temporal Change by Species & Site (6 Focal Spp.)
#   3. Abundance Map 2: Site-Grouped Total Abundance Change (Δ ln_abund_100m2)
#   4. Richness Map 1: Significant Temporal Change by Family & Site (6 Families)
#   5. Richness Map 2: Site-Grouped Total Block Richness Change (Δ richness_50m2)
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
  library(rnaturalearth)
  library(rnaturalearthdata)
  library(patchwork)
})

# ------------------------------------------------------------------------------
# 0. Configuration & Spatial Basemap
# ------------------------------------------------------------------------------
INPUT_CSV  <- "ep_m2_cryptic_fish_all.csv"
OUTPUT_DIR <- "outputs_gbr_coralsea_maps"
if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)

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

SYS_SHAPES <- c(
  "GBR Inshore"  = 24, # filled triangle
  "GBR Offshore" = 21, # filled circle
  "Coral Sea"    = 23  # filled diamond
)

# High/medium-resolution Natural Earth land polygons (Australia & PNG)
land_sf <- ne_countries(scale = "medium", country = c("Australia", "Papua New Guinea"),
                        returnclass = "sf")

qld_towns <- tribble(
  ~town,        ~lon,   ~lat,
  "Cooktown",   145.25, -15.47,
  "Cairns",     145.77, -16.92,
  "Townsville", 146.82, -19.26,
  "Mackay",     149.19, -21.14,
  "Gladstone",  151.25, -23.84
)

# ------------------------------------------------------------------------------
# 1. Load Data & Compute v5 Standardized Richness & Abundance Metrics
# ------------------------------------------------------------------------------
cat("1. Loading", INPUT_CSV, "and computing v5 standardized metrics...\n")
raw_df <- read_csv(INPUT_CSV, show_col_types = FALSE) %>%
  mutate(
    survey_date_parsed = as.Date(survey_date, format = "%d/%m/%Y"),
    year = as.integer(format(survey_date_parsed, "%Y"))
  )

surveys_meta <- raw_df %>%
  group_by(survey_id) %>%
  summarise(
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
  mutate(n_blocks = if_else(program == "RLS", 2L, obs_blocks))

valid_fish <- raw_df %>%
  filter(species_name != "No species found") %>%
  mutate(family = replace_na(family, "Unclassified"))

# Survey-level Block Richness (richness_50m2) & Transect Density (abund_100m2)
srv_rich <- valid_fish %>%
  group_by(survey_id, block) %>%
  summarise(blk_sp = n_distinct(species_name), .groups = "drop") %>%
  group_by(survey_id) %>%
  summarise(sum_blk_sp = sum(blk_sp), .groups = "drop")

srv_abund <- valid_fish %>%
  group_by(survey_id) %>%
  summarise(sum_total = sum(total, na.rm = TRUE), .groups = "drop")

surveys <- surveys_meta %>%
  left_join(srv_rich, by = "survey_id") %>%
  left_join(srv_abund, by = "survey_id") %>%
  mutate(
    sum_blk_sp     = replace_na(sum_blk_sp, 0),
    sum_total      = replace_na(sum_total, 0),
    richness_50m2  = sum_blk_sp / n_blocks,
    abund_100m2    = sum_total * (2.0 / n_blocks),
    ln_abund_100m2 = log1p(abund_100m2),
    period         = if_else(year <= 2017, "2010–2017", "2018–2026")
  )

# Site-Year rollup & total years per site_code
site_years_all <- surveys %>%
  group_by(site_code, site_name, location, year, period) %>%
  summarise(
    latitude      = mean(latitude, na.rm = TRUE),
    longitude     = mean(longitude, na.rm = TRUE),
    n_surveys     = n_distinct(survey_id),
    richness_50m2 = mean(richness_50m2),
    abund_100m2   = mean(abund_100m2),
    .groups       = "drop"
  ) %>%
  mutate(ln_abund_100m2 = log1p(abund_100m2))

nyears_lookup <- site_years_all %>%
  distinct(site_code, year) %>%
  count(site_code, name = "n_years_total")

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

gbr_cs_sy <- site_years_all %>%
  inner_join(region_lookup, by = "location") %>%
  left_join(nyears_lookup, by = "site_code") %>%
  mutate(region = factor(region, levels = ORDER_9))

sites_all_570 <- gbr_cs_sy %>%
  group_by(system, sector, region, site_code, site_name, n_years_total) %>%
  summarise(
    latitude  = mean(latitude),
    longitude = mean(longitude),
    is_repeat = first(n_years_total) >= 2,
    .groups   = "drop"
  )

rep_sy <- gbr_cs_sy %>% filter(n_years_total >= 2)
rep_surveys <- surveys %>%
  filter(site_code %in% rep_sy$site_code) %>%
  inner_join(region_lookup, by = "location")

paired_codes <- rep_sy %>%
  distinct(site_code, period) %>%
  count(site_code) %>%
  filter(n == 2) %>%
  pull(site_code) %>%
  sort()

unpaired_rep_sites <- sites_all_570 %>%
  filter(is_repeat, !(site_code %in% paired_codes))

# ------------------------------------------------------------------------------
# 2. Helper: Base Cartographic Theme & Diverging Palette
# ------------------------------------------------------------------------------
base_map_gg <- function(xlim = c(141.4, 157.0), ylim = c(-25.2, -9.2), show_dividers = TRUE) {
  g <- ggplot() +
    geom_sf(data = land_sf, fill = "#E6E1D6", color = "#64748B", linewidth = 0.35) +
    geom_point(data = qld_towns, aes(x = lon, y = lat), shape = 15, size = 1.6, color = "#334155") +
    geom_text(data = qld_towns, aes(x = lon - 0.16, y = lat, label = town),
              hjust = 1, size = 2.5, fontface = "bold", color = "#334155")
  if (show_dividers) {
    g <- g +
      geom_hline(yintercept = c(-15.60, -19.50), linetype = "dashed",
                 color = "#475569", linewidth = 0.4, alpha = 0.7)
  }
  g +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
    labs(x = "Longitude (°E)", y = "Latitude (°S)") +
    theme_bw(base_size = 10) +
    theme(
      panel.background = element_rect(fill = "#EBF4FA"),
      panel.grid.major = element_line(color = "#94A3B8", linetype = "dotted", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      plot.title       = element_text(face = "bold", size = 10)
    )
}

DIV_COLORS <- c("#991B1B", "#DC2626", "#FCA5A5", "#F8FAFC", "#5EEAD4", "#0D9488", "#115E59")

# Within-site transect significance test helper (returns logical p < 0.05)
test_within_site_sig <- function(years, periods, vals) {
  if (length(vals) < 4 || sd(vals) == 0) return(FALSE)
  p_lr <- if (sd(years) > 0) summary(lm(vals ~ years))$coefficients[2, 4] else 1.0
  v1 <- vals[periods == "2010–2017"]
  v2 <- vals[periods == "2018–2026"]
  p_w <- 1.0
  p_m <- 1.0
  if (length(v1) >= 2 && length(v2) >= 2 && (sd(v1) + sd(v2) > 0)) {
    p_w <- tryCatch(t.test(v2, v1)$p.value, error = function(e) 1.0)
    p_m <- tryCatch(suppressWarnings(wilcox.test(v2, v1, exact = FALSE)$p.value), error = function(e) 1.0)
  }
  min(c(p_lr, p_w, p_m), na.rm = TRUE) < 0.05
}

# ------------------------------------------------------------------------------
# 3. Map 0: Regional Overview Map (9 Shelf x Latitude Regions + Shelf Insets)
# ------------------------------------------------------------------------------
cat("2. Rendering Regional Overview Map (9 Regions)...\n")
p_reg_main <- base_map_gg(c(141.4, 157.0), c(-25.2, -9.2)) +
  geom_point(data = filter(sites_all_570, !is_repeat),
             aes(x = longitude, y = latitude, color = region, shape = system),
             fill = "white", size = 1.9, stroke = 0.6, alpha = 0.65) +
  geom_point(data = filter(sites_all_570, is_repeat),
             aes(x = longitude, y = latitude, fill = region, shape = system),
             color = "#0F172A", size = 2.9, stroke = 0.45, alpha = 0.92) +
  scale_fill_manual(values = REG_COLORS, name = "Region (n_years >= 2)") +
  scale_color_manual(values = REG_COLORS, guide = "none") +
  scale_shape_manual(values = SYS_SHAPES, name = "System") +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 3.5))) +
  labs(title = "A. Great Barrier Reef & Coral Sea Survey Footprint (370 Repeat / 570 Total Sites)")

p_reg_b <- base_map_gg(c(142.7, 148.55), c(-19.45, -10.60)) +
  geom_point(data = filter(sites_all_570, is_repeat),
             aes(x = longitude, y = latitude, fill = region, shape = system),
             color = "#0F172A", size = 3.1, stroke = 0.45, show.legend = FALSE) +
  scale_fill_manual(values = REG_COLORS) +
  scale_shape_manual(values = SYS_SHAPES) +
  labs(title = "B. Northern & Central GBR Shelf")

p_reg_c <- base_map_gg(c(148.0, 152.85), c(-24.20, -19.55), show_dividers = FALSE) +
  geom_point(data = filter(sites_all_570, is_repeat),
             aes(x = longitude, y = latitude, fill = region, shape = system),
             color = "#0F172A", size = 3.2, stroke = 0.45, show.legend = FALSE) +
  scale_fill_manual(values = REG_COLORS) +
  scale_shape_manual(values = SYS_SHAPES) +
  labs(title = "C. Southern GBR Shelf")

p_reg_layout <- (p_reg_main | (p_reg_b / p_reg_c)) +
  plot_layout(widths = c(1.45, 1), guides = "collect") &
  theme(legend.position = "bottom")

ggsave(file.path(OUTPUT_DIR, "map0_gbr_coralsea_9regions.png"),
       p_reg_layout, width = 16.5, height = 10.5, dpi = 300)

# ------------------------------------------------------------------------------
# 4. Site-Grouped Change Tables & Maps (Abundance Map 2 & Richness Map 2)
# ------------------------------------------------------------------------------
cat("3. Computing paired site-grouped shifts and rendering Site-Grouped Maps...\n")

site_sig_tbl <- rep_surveys %>%
  filter(site_code %in% paired_codes) %>%
  group_by(site_code) %>%
  summarise(
    sig_abund_site = test_within_site_sig(year, period, ln_abund_100m2),
    sig_rich_site  = test_within_site_sig(year, period, richness_50m2),
    .groups = "drop"
  )

paired_site_deltas <- rep_sy %>%
  filter(site_code %in% paired_codes) %>%
  group_by(system, sector, region, site_code, site_name, period) %>%
  summarise(
    latitude       = mean(latitude),
    longitude      = mean(longitude),
    richness_50m2  = mean(richness_50m2),
    abund_100m2    = mean(abund_100m2),
    ln_abund_100m2 = mean(ln_abund_100m2),
    .groups        = "drop"
  ) %>%
  pivot_wider(
    id_cols     = c(system, sector, region, site_code, site_name),
    names_from  = period,
    values_from = c(latitude, longitude, richness_50m2, abund_100m2, ln_abund_100m2)
  ) %>%
  transmute(
    system, sector, region, site_code, site_name,
    latitude  = (`latitude_2010–2017` + `latitude_2018–2026`) / 2,
    longitude = (`longitude_2010–2017` + `longitude_2018–2026`) / 2,
    d_ln      = `ln_abund_100m2_2018–2026` - `ln_abund_100m2_2010–2017`,
    d_abund   = `abund_100m2_2018–2026` - `abund_100m2_2010–2017`,
    d_rich    = `richness_50m2_2018–2026` - `richness_50m2_2010–2017`
  ) %>%
  left_join(site_sig_tbl, by = "site_code")

write_csv(paired_site_deltas, file.path(OUTPUT_DIR, "paired_sites_2010_17_vs_2018_26_deltas.csv"))

render_site_grouped_map <- function(df_delta, val_col, sig_col, lim_val, cbar_label, main_title, out_file) {
  df_plot <- df_delta %>%
    mutate(
      val_clip = pmax(-lim_val, pmin(lim_val, .data[[val_col]])),
      abs_mag  = abs(.data[[val_col]]),
      is_sig   = .data[[sig_col]]
    ) %>%
    arrange(is_sig, abs_mag)

  add_layers <- function(g) {
    g +
      geom_point(data = unpaired_rep_sites,
                 aes(x = longitude, y = latitude, shape = system),
                 fill = "white", color = "#94A3B8", size = 2.0, stroke = 0.5) +
      geom_point(data = filter(df_plot, !is_sig),
                 aes(x = longitude, y = latitude, fill = val_clip, shape = system, size = abs_mag),
                 color = "#1E293B", stroke = 0.45, alpha = 0.90) +
      geom_point(data = filter(df_plot, is_sig),
                 aes(x = longitude, y = latitude, shape = system, size = abs_mag * 1.35),
                 fill = NA, color = "#F59E0B", stroke = 1.5, show.legend = FALSE) +
      geom_point(data = filter(df_plot, is_sig),
                 aes(x = longitude, y = latitude, fill = val_clip, shape = system, size = abs_mag),
                 color = "#0F172A", stroke = 0.95, alpha = 0.98) +
      scale_fill_gradientn(colors = DIV_COLORS, limits = c(-lim_val, lim_val), name = cbar_label) +
      scale_shape_manual(values = SYS_SHAPES, name = "System") +
      scale_size_continuous(range = c(2.2, 5.4), guide = "none")
  }

  p_a <- add_layers(base_map_gg(c(141.4, 157.0), c(-25.2, -9.2))) +
    labs(title = main_title)
  p_b <- add_layers(base_map_gg(c(142.7, 148.55), c(-19.45, -10.60))) +
    labs(title = "B. Northern & Central GBR Cross-Shelf Zoom") + theme(legend.position = "none")
  p_c <- add_layers(base_map_gg(c(148.0, 152.85), c(-24.20, -19.55), show_dividers = FALSE)) +
    labs(title = "C. Southern GBR Cross-Shelf Zoom") + theme(legend.position = "none")

  comb <- (p_a | (p_b / p_c)) +
    plot_layout(widths = c(1.45, 1), guides = "collect") &
    theme(legend.position = "bottom")

  ggsave(file.path(OUTPUT_DIR, out_file), comb, width = 16.8, height = 10.6, dpi = 300)
}

render_site_grouped_map(
  paired_site_deltas, "d_ln", "sig_abund_site", lim_val = 2.0,
  cbar_label = "Δ ln(abund_100m2 + 1) [2018–26 minus 2010–17]",
  main_title = "A. Site-Grouped Temporal Change in Cryptic Fish Abundance (n = 278 Paired Sites)",
  out_file   = "abundance_map2_site_grouped_change.png"
)

render_site_grouped_map(
  paired_site_deltas, "d_rich", "sig_rich_site", lim_val = 5.0,
  cbar_label = "Δ richness_50m2 (spp./50 m²) [2018–26 minus 2010–17]",
  main_title = "A. Site-Grouped Temporal Change in Cryptic Fish Block Richness (n = 278 Paired Sites)",
  out_file   = "richness_map2_site_grouped_change.png"
)

# ------------------------------------------------------------------------------
# 5. Abundance Map 1: Significant Temporal Change by Species & Site (6 Focal Spp.)
# ------------------------------------------------------------------------------
cat("4. Rendering Abundance Map 1 (6 Focal Indicator Species)...\n")
focal_species <- c(
  "Eviota teresae", "Paracirrhites arcatus", "Myripristis kuntee",
  "Cheilodipterus quinquelineatus", "Amblygobius phalaena", "Eviota prasites"
)

# Transect-level species ln(abund_100m2 + 1) across paired sites
paired_surveys <- rep_surveys %>% filter(site_code %in% paired_codes)

srv_focal_sp <- valid_fish %>%
  filter(survey_id %in% paired_surveys$survey_id, species_name %in% focal_species) %>%
  group_by(survey_id, species_name) %>%
  summarise(tot = sum(total, na.rm = TRUE), .groups = "drop")

full_srv_sp_grid <- expand_grid(
  survey_id    = paired_surveys$survey_id,
  species_name = focal_species
) %>%
  left_join(paired_surveys %>% select(survey_id, site_code, system, latitude, longitude, year, period, n_blocks),
            by = "survey_id") %>%
  left_join(srv_focal_sp, by = c("survey_id", "species_name")) %>%
  mutate(
    tot         = replace_na(tot, 0),
    abund_100m2 = tot * (2.0 / n_blocks),
    ln_sp       = log1p(abund_100m2)
  )

# Within-site significance per (site_code, species_name)
sp_site_sig <- full_srv_sp_grid %>%
  group_by(site_code, species_name) %>%
  summarise(
    n_pres = sum(tot > 0),
    is_sig = (n_pres >= 2) && test_within_site_sig(year, period, ln_sp),
    .groups = "drop"
  )

# Paired period Δ ln(mean_density + 1) per (site_code, species_name)
sp_site_deltas <- full_srv_sp_grid %>%
  group_by(system, site_code, year, period, species_name) %>%
  summarise(
    latitude  = mean(latitude),
    longitude = mean(longitude),
    sy_dens   = mean(abund_100m2),
    .groups   = "drop"
  ) %>%
  group_by(system, site_code, period, species_name) %>%
  summarise(
    latitude  = mean(latitude),
    longitude = mean(longitude),
    per_ln    = log1p(mean(sy_dens)),
    .groups   = "drop"
  ) %>%
  pivot_wider(names_from = period, values_from = c(latitude, longitude, per_ln)) %>%
  transmute(
    system, site_code, species_name,
    latitude    = (`latitude_2010–2017` + `latitude_2018–2026`) / 2,
    longitude   = (`longitude_2010–2017` + `longitude_2018–2026`) / 2,
    is_occupied = (`per_ln_2010–2017` > 0) | (`per_ln_2018–2026` > 0),
    d_ln_sp     = `per_ln_2018–2026` - `per_ln_2010–2017`,
    d_clip      = pmax(-1.8, pmin(1.8, d_ln_sp)),
    abs_mag     = abs(d_ln_sp)
  ) %>%
  left_join(sp_site_sig, by = c("site_code", "species_name")) %>%
  mutate(species_name = factor(species_name, levels = focal_species)) %>%
  arrange(is_sig, abs_mag)

p_abund_map1 <- base_map_gg(c(141.5, 156.8), c(-24.8, -9.4)) +
  geom_point(data = filter(sp_site_deltas, !is_occupied),
             aes(x = longitude, y = latitude), shape = 3, size = 1.1, color = "#94A3B8", alpha = 0.6) +
  geom_point(data = filter(sp_site_deltas, is_occupied, !is_sig),
             aes(x = longitude, y = latitude, fill = d_clip, shape = system, size = abs_mag),
             color = "#1E293B", stroke = 0.4, alpha = 0.88) +
  geom_point(data = filter(sp_site_deltas, is_occupied, is_sig),
             aes(x = longitude, y = latitude, shape = system, size = abs_mag * 1.35),
             fill = NA, color = "#F59E0B", stroke = 1.4, show.legend = FALSE) +
  geom_point(data = filter(sp_site_deltas, is_occupied, is_sig),
             aes(x = longitude, y = latitude, fill = d_clip, shape = system, size = abs_mag),
             color = "#0F172A", stroke = 0.9, alpha = 0.98) +
  facet_wrap(~ species_name, ncol = 3) +
  scale_fill_gradientn(colors = DIV_COLORS, limits = c(-1.8, 1.8),
                       name = "Δ ln(density / 100 m² + 1) [2018–26 minus 2010–17]") +
  scale_shape_manual(values = SYS_SHAPES, name = "System") +
  scale_size_continuous(range = c(1.8, 4.6), guide = "none") +
  labs(title = "Abundance Map 1: Significant Temporal Change by Species & Site (n = 278 Paired Sites)") +
  theme(
    strip.text      = element_text(face = "bold.italic", size = 10),
    legend.position = "bottom"
  )

ggsave(file.path(OUTPUT_DIR, "abundance_map1_species_site_change.png"),
       p_abund_map1, width = 16.8, height = 11.4, dpi = 300)

# ------------------------------------------------------------------------------
# 6. Richness Map 1: Significant Temporal Change by Family & Site (6 Families)
# ------------------------------------------------------------------------------
cat("5. Rendering Richness Map 1 (6 Dominant Cryptic Fish Families)...\n")
focal_families <- c(
  "Cirrhitidae", "Holocentridae", "Serranidae",
  "Gobiidae", "Apogonidae", "Blenniidae"
)

srv_focal_fam <- valid_fish %>%
  filter(survey_id %in% paired_surveys$survey_id, family %in% focal_families) %>%
  group_by(survey_id, block, family) %>%
  summarise(blk_sp = n_distinct(species_name), .groups = "drop") %>%
  group_by(survey_id, family) %>%
  summarise(sum_blk_sp = sum(blk_sp), .groups = "drop")

full_srv_fam_grid <- expand_grid(
  survey_id = paired_surveys$survey_id,
  family    = focal_families
) %>%
  left_join(paired_surveys %>% select(survey_id, site_code, system, latitude, longitude, year, period, n_blocks),
            by = "survey_id") %>%
  left_join(srv_focal_fam, by = c("survey_id", "family")) %>%
  mutate(
    sum_blk_sp    = replace_na(sum_blk_sp, 0),
    fam_rich_50m2 = sum_blk_sp / n_blocks
  )

fam_site_sig <- full_srv_fam_grid %>%
  group_by(site_code, family) %>%
  summarise(
    n_pres = sum(fam_rich_50m2 > 0),
    is_sig = (n_pres >= 2) && test_within_site_sig(year, period, fam_rich_50m2),
    .groups = "drop"
  )

fam_site_deltas <- full_srv_fam_grid %>%
  group_by(system, site_code, year, period, family) %>%
  summarise(
    latitude = mean(latitude),
    longitude = mean(longitude),
    sy_rich = mean(fam_rich_50m2),
    .groups = "drop"
  ) %>%
  group_by(system, site_code, period, family) %>%
  summarise(
    latitude = mean(latitude),
    longitude = mean(longitude),
    per_rich = mean(sy_rich),
    .groups = "drop"
  ) %>%
  pivot_wider(names_from = period, values_from = c(latitude, longitude, per_rich)) %>%
  transmute(
    system, site_code, family,
    latitude    = (`latitude_2010–2017` + `latitude_2018–2026`) / 2,
    longitude   = (`longitude_2010–2017` + `longitude_2018–2026`) / 2,
    is_occupied = (`per_rich_2010–2017` > 0) | (`per_rich_2018–2026` > 0),
    d_rich_fam  = `per_rich_2018–2026` - `per_rich_2010–2017`,
    d_clip      = pmax(-1.8, pmin(1.8, d_rich_fam)),
    abs_mag     = abs(d_rich_fam)
  ) %>%
  left_join(fam_site_sig, by = c("site_code", "family")) %>%
  mutate(family = factor(family, levels = focal_families)) %>%
  arrange(is_sig, abs_mag)

p_rich_map1 <- base_map_gg(c(141.5, 156.8), c(-24.8, -9.4)) +
  geom_point(data = filter(fam_site_deltas, !is_occupied),
             aes(x = longitude, y = latitude), shape = 3, size = 1.1, color = "#94A3B8", alpha = 0.6) +
  geom_point(data = filter(fam_site_deltas, is_occupied, !is_sig),
             aes(x = longitude, y = latitude, fill = d_clip, shape = system, size = abs_mag),
             color = "#1E293B", stroke = 0.4, alpha = 0.88) +
  geom_point(data = filter(fam_site_deltas, is_occupied, is_sig),
             aes(x = longitude, y = latitude, shape = system, size = abs_mag * 1.35),
             fill = NA, color = "#F59E0B", stroke = 1.4, show.legend = FALSE) +
  geom_point(data = filter(fam_site_deltas, is_occupied, is_sig),
             aes(x = longitude, y = latitude, fill = d_clip, shape = system, size = abs_mag),
             color = "#0F172A", stroke = 0.9, alpha = 0.98) +
  facet_wrap(~ family, ncol = 3) +
  scale_fill_gradientn(colors = DIV_COLORS, limits = c(-1.8, 1.8),
                       name = "Δ Family richness_50m2 (spp. / 50 m²) [2018–26 minus 2010–17]") +
  scale_shape_manual(values = SYS_SHAPES, name = "System") +
  scale_size_continuous(range = c(1.8, 4.6), guide = "none") +
  labs(title = "Richness Map 1: Significant Temporal Change by Family & Site (n = 278 Paired Sites)") +
  theme(
    strip.text      = element_text(face = "bold", size = 10),
    legend.position = "bottom"
  )

ggsave(file.path(OUTPUT_DIR, "richness_map1_family_site_change.png"),
       p_rich_map1, width = 16.8, height = 11.4, dpi = 300)

cat("Done! All 5 high-resolution maps and paired site delta tables saved to:", OUTPUT_DIR, "\n")
