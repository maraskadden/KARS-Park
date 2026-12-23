# R code for "Benthic Infaunal and Sediment Responses to Segmented
# Rock Wave Breaks in a Subtropical Lagoon: A BACI Case Study"


library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(car)

DATA_DIR <- "."                                      
f_tidy   <- file.path(DATA_DIR, "Tidy_KSC.xlsx")     

raw_full <- read_excel(f_tidy, sheet = "diversity_indices") %>%
  transmute(
    site = Site,
    date = as.Date(Date),
    season_label = ifelse(Season == "Winter/Spring", "Winter", Season),
    rep = Replicate,
    richness = Richness,
    abundance_per_sqm = Density_per_m2,
    shannon = Shannon_H,
    inv_simpson = Inverse_Simpson,
    n_individuals = Total_Count,
    treatment = ifelse(Site == "KSC Control", "Control", "Treatment"),  
    sqrt_abund = sqrt(Density_per_m2)
  )

stopifnot(nrow(raw_full) == 167, n_distinct(raw_full$date) == 8,
          n_distinct(raw_full$site) == 7, !anyNA(raw_full))

## SECTION 1 -- First three sampling dates
season_map <- c("2022-02-22" = "Winter 2021-22",     
                "2022-11-19" = "Fall 2022",
                "2023-02-03" = "Winter 2022-23")

master <- raw_full %>%
  filter(as.character(date) %in% names(season_map)) %>%
  mutate(
    season = unname(season_map[as.character(date)]),
    period = ifelse(str_detect(season, "2021"), "Before", "After")
  )

cat("\n================ SECTION 1: master data (n =", nrow(master), ") ================\n")
print(table(master$site, master$season))

## -- Test 1a: Two-way ANOVA, Site x Season, sqrt(abundance)
cat("\n--- Two-way ANOVA: Site x Season on sqrt(abundance) ---\n")
m1 <- lm(sqrt_abund ~ site * season, data = master)
print(Anova(m1, type = 2))

## -- Test 1b: Two-way ANOVA, Site x Season, richness
cat("\n--- Two-way ANOVA: Site x Season on richness ---\n")
m2 <- lm(richness ~ site * season, data = master)
print(Anova(m2, type = 2))

## -- Test 1c: BACI ANOVA, Treatment x Period, sqrt(abundance)
cat("\n--- BACI ANOVA: Treatment x Period on sqrt(abundance) ---\n")
m3 <- lm(sqrt_abund ~ treatment * period, data = master)
print(Anova(m3, type = 2))
print(master %>% group_by(treatment, period) %>%
        summarise(mean = mean(abundance_per_sqm), sd = sd(abundance_per_sqm),
                  n = n(), .groups = "drop"))

## -- Test 1d: BACI ANOVA, Treatment x Period, richness
cat("\n--- BACI ANOVA: Treatment x Period on richness ---\n")
m4 <- lm(richness ~ treatment * period, data = master)
print(Anova(m4, type = 2))
print(master %>% group_by(treatment, period) %>%
        summarise(mean = mean(richness), sd = sd(richness), n = n(), .groups = "drop"))

## SECTION 2 -- Simpson's diversity (inverse, 1/D): paired winter-to-winter tests
simpson <- read_excel(f_tidy, sheet = "diversity_site_means") %>%
  mutate(Date = as.character(as.Date(Date))) %>%
  filter(Date %in% c("2022-02-22", "2023-02-03")) %>%
  select(Date, Site, Inverse_Simpson_mean) %>%
  pivot_wider(names_from = Date, values_from = Inverse_Simpson_mean) %>%
  arrange(Site)

before <- setNames(simpson[["2022-02-22"]], simpson$Site)
after  <- setNames(simpson[["2023-02-03"]], simpson$Site)
stopifnot(length(before) == 7, !anyNA(before), !anyNA(after))

cat("\n================ SECTION 2: inverse Simpson, Winter 21-22 vs Winter 22-23 ================\n")
cat("\n--- Paired t-test, all 7 sites ---\n")
print(t.test(before, after, paired = TRUE))
cat("\n--- Wilcoxon signed-rank test, all 7 sites ---\n")
print(wilcox.test(before, after, paired = TRUE))

cat("\n--- Paired t-test, treatment sites ONLY (excl. control) ---\n")
trt_idx <- names(before) != "KSC Control"            
print(t.test(before[trt_idx], after[trt_idx], paired = TRUE))

cat("\nControl site change:", before["KSC Control"], "->", after["KSC Control"],
    " delta =", after["KSC Control"] - before["KSC Control"], "\n")
cat("Treatment site deltas:\n")
print(round(after[trt_idx] - before[trt_idx], 3))

## SECTION 3 -- All eight sampling dates
cat("\n================ SECTION 3: 8-date dataset (n =", nrow(raw_full), ") ================\n")
print(raw_full %>% count(date, season_label, treatment))
cat("\nKSC 6, Fall 2022: replicate 2 has no raw counts, so two grabs are used:\n")
print(raw_full %>% filter(site == "KSC 6", date == as.Date("2022-11-19")))

## SECTION 4 -- Season-matched Treatment x Year ANOVAs
cat("\n================ SECTION 4: season-matched Treatment x Year tests ================\n")

## -- Winter only: Feb 2022 (pre) vs Feb 2023 & Dec 2023 (post)
winter <- raw_full %>% filter(season_label == "Winter") %>%
  mutate(period = ifelse(date == as.Date("2022-02-22"), "Before", "After"))
stopifnot(setequal(winter$period, c("Before", "After")))

cat("\n--- Winter only: pre vs. post, sqrt(abundance) ---\n")
print(Anova(lm(sqrt_abund ~ treatment * period, data = winter), type = 2))
print(winter %>% group_by(treatment, period) %>%
        summarise(mean = mean(abundance_per_sqm), n = n(), .groups = "drop"))

cat("\n--- Winter only: pre vs. post, richness ---\n")
print(Anova(lm(richness ~ treatment * period, data = winter), type = 2))
print(winter %>% group_by(treatment, period) %>%
        summarise(mean = mean(richness), n = n(), .groups = "drop"))

## Fall 2022 vs Fall 2023
fall <- raw_full %>% filter(season_label == "Fall") %>% mutate(year = format(date, "%Y"))
cat("\n--- Fall '22 vs. Fall '23, sqrt(abundance) ---\n")
print(Anova(lm(sqrt_abund ~ treatment * year, data = fall), type = 2))
cat("\n--- Fall '22 vs. Fall '23, richness ---\n")
print(Anova(lm(richness ~ treatment * year, data = fall), type = 2))

## Spring 2023 vs Spring 2024
spring <- raw_full %>% filter(season_label == "Spring") %>% mutate(year = format(date, "%Y"))
cat("\n--- Spring '23 vs. Spring '24, sqrt(abundance) ---\n")
print(Anova(lm(sqrt_abund ~ treatment * year, data = spring), type = 2))
cat("\n--- Spring '23 vs. Spring '24, richness ---\n")
print(Anova(lm(richness ~ treatment * year, data = spring), type = 2))

## Summer: only one date -- descriptive only
summer <- raw_full %>% filter(season_label == "Summer")
cat("\n--- Summer (only 1 sampling date -- descriptive only) ---\n")
print(summer %>% group_by(treatment) %>%
        summarise(mean_abund = mean(abundance_per_sqm), sd_abund = sd(abundance_per_sqm),
                  mean_rich = mean(richness), sd_rich = sd(richness), n = n(), .groups = "drop"))

## SECTION 5 -- Environmental and sediment data, merged for correlation / regression
env <- read_excel(f_tidy, sheet = "water_quality") %>%
  transmute(site = Site, date = as.Date(Date), temp = Temp_C, do_pct = DO_pct,
            do_mgl = DO_mgL, salinity = Salinity_ppt, pH = pH, depth = Depth_m)

sed <- read_excel(f_tidy, sheet = "sediment_organic_water") %>%
  transmute(site = Location, date = as.Date(Date),
            pct_water = Pct_Water, pct_organic = Pct_Organic)

full_merged <- raw_full %>%
  left_join(env, by = c("site", "date")) %>%
  left_join(sed, by = c("site", "date"))
stopifnot(nrow(full_merged) == nrow(raw_full))

cat("\n================ SECTION 5: merged dataset (n =", nrow(full_merged), ") ================\n")
cat("Missing environmental and sediment data:\n")
print(colSums(is.na(full_merged[, c("temp", "do_mgl", "pH", "salinity", "pct_organic")])))

## SECTION 6 -- Correlations (richness vs. environment) and multiple regression with VIF
d_corr <- full_merged %>%
  filter(!is.na(richness), !is.na(do_mgl), !is.na(pH), !is.na(salinity), !is.na(temp))

cat("\n================ SECTION 6: correlations with richness (n =", nrow(d_corr), ") ================\n")
vars <- c("abundance_per_sqm", "do_mgl", "pH", "salinity", "temp", "pct_organic")
for (v in vars) {
  sub <- d_corr %>% filter(!is.na(.data[[v]]))
  ct <- cor.test(sub$richness, sub[[v]])
  cat(sprintf("richness vs %-20s r=%6.2f  p=%7.4f  n=%d\n", v, ct$estimate, ct$p.value, nrow(sub)))
}

cat("\n--- Multiple regression: richness ~ all predictors ---\n")
reg_data <- d_corr %>% filter(!is.na(pct_organic))
mod <- lm(richness ~ abundance_per_sqm + do_mgl + pH + salinity + temp + pct_organic,
          data = reg_data)
print(summary(mod))

cat("\n--- Variance Inflation Factors (multicollinearity check) ---\n")
print(vif(mod))

## SEASON GRAPH
library(ggplot2)
d <- raw_full %>%
  group_by(date, season_label, treatment) %>%
  summarise(abundance = mean(abundance_per_sqm), richness = mean(richness),
            shannon = mean(shannon), .groups = "drop") %>%
  mutate(period = factor(paste0("P", match(date, sort(unique(date)))),
                         levels = paste0("P", 1:8)))

date_labels <- d %>%
  distinct(period, date, season_label) %>%
  arrange(period) %>%
  mutate(
    season_year = paste(season_label, format(date, "%Y")),
    xlab = ifelse(period == "P1", paste0(season_year, "*"), season_year)
  )
label_vec <- date_labels$xlab
caption_text <- "*Pre-construction baseline survey"

# season shading rectangles (one per period, full height)
season_colors <- c("Winter" = "#8CB6D9", "Spring" = "#8FCB8F",
                   "Summer" = "#F2CB4E", "Fall" = "#D97E3B")
rects <- date_labels %>%
  mutate(xmin = as.numeric(period) - 0.5, xmax = as.numeric(period) + 0.5)

make_panel <- function(yvar, ylab, title) {
  dd <- d
  dd$y <- dd[[yvar]]
  ggplot() +
    geom_rect(data = rects, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf,
                                fill = season_label), alpha = 0.35, inherit.aes = FALSE) +
    scale_fill_manual(values = season_colors, name = "Season", drop = FALSE) +
    geom_line(data = dd, aes(x = as.numeric(period), y = y, color = treatment,
                             linetype = treatment), linewidth = 1.1) +
    geom_point(data = dd, aes(x = as.numeric(period), y = y, color = treatment,
                              shape = treatment), size = 3.2) +
    scale_color_manual(values = c("Treatment" = "#1f5fa6", "Control" = "#e07b1a"), name = "Group") +
    scale_shape_manual(values = c("Treatment" = 16, "Control" = 15), name = "Group") +
    scale_linetype_manual(values = c("Treatment" = "solid", "Control" = "dashed"), name = "Group") +
    scale_x_continuous(breaks = as.numeric(date_labels$period), labels = label_vec,
                       expand = c(0.02, 0.02)) +
    labs(title = title, x = NULL, y = ylab) +
    theme_minimal(base_size = 20) +
    theme(
      plot.title = element_text(size = 22, face = "bold", margin = margin(b = 8)),
      axis.text.x = element_text(size = 16, angle = 30, hjust = 1, vjust = 1),
      axis.text.y = element_text(size = 16),
      axis.title.y = element_text(size = 18, margin = margin(r = 10)),
      legend.title = element_text(size = 16),
      legend.text = element_text(size = 15),
      legend.position = "right",
      panel.grid.minor = element_blank(),
      plot.margin = margin(t = 10, r = 10, b = 6, l = 6)
    )
}

p_abund <- make_panel("abundance", expression("Abundance (ind. "*m^-2*")"), "Abundance (per m\u00b2)")
p_rich  <- make_panel("richness", "Species Richness", "Species Richness")
p_shan  <- make_panel("shannon", "Shannon Diversity (H')", "Shannon Diversity")

have_patchwork <- requireNamespace("patchwork", quietly = TRUE)
if (have_patchwork) {
  library(patchwork)
  combined <- p_abund / p_rich / p_shan +
    plot_layout(guides = "collect") +
    plot_annotation(caption = caption_text) &
    theme(legend.position = "right",
          plot.caption = element_text(size = 13, hjust = 0, margin = margin(t = 12), color = "#444444"))
  ggsave("Figure1_stacked.png", combined, width = 13, height = 15.5, dpi = 300, bg = "white")
} else {
  library(gridExtra)
  g <- arrangeGrob(p_abund, p_rich, p_shan, ncol = 1,
                   bottom = grid::textGrob(caption_text, x = 0.02, hjust = 0))
  ggsave("Figure1_stacked.png", g, width = 12, height = 15, dpi = 300, bg = "white")
}

cat("\n\n================ DONE ================\n")
