
## C1P1 - biodiversity and ecological succession ####

source("00_setup_paths_packages_FINAL.R")
source("01_Common_ARMS_Ecology_FINAL.R")

conflicts_prefer(
  dplyr::filter,
  dplyr::lag,
  base::union,
  base::setdiff,
  base::intersect,
  ggplot2::ggsave,
  ggplot2::aes
)


## data ####

ps_rf_list <- readRDS(file.path(output_dir, "ps_rarefied_by_fraction.rds"))

n_samples_by_fraction <- map_int(ps_rf_list, nsamples)
stopifnot(
  identical(names(ps_rf_list), frac_lev),
  identical(unname(n_samples_by_fraction), c(24L, 24L, 22L))
)
n_samples_by_fraction

dir.create(file.path(plots_dir, "PAPER"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(plots_dir, "Support_Documents"), recursive = TRUE, showWarnings = FALSE)


## community matrices ####

multivar_dat <- tibble(fraction = frac_labels, ps = ps_rf_list) %>%
  mutate(
    ps_clean = map(ps, ~ prune_taxa(taxa_sums(.x) > 0, .x)),
    mat = map(ps_clean, ~ otu_table(.x) %>% t() %>% as.data.frame()),
    meta = map(ps_clean, ~ sample_data(.x) %>% as_tibble() %>%
      mutate(
        stage_f = factor(stage, levels = stage_lev, labels = stage_labels),
        habitat_f = factor(habitat, levels = hab_lev, labels = hab_labels)
      )),
    tax = map(ps_clean, ~ tax_table(.x) %>% as_tibble())
  )

stopifnot(all(map2_lgl(
  multivar_dat$mat,
  multivar_dat$meta,
  ~ identical(rownames(.x), .y$new_sample_code) &&
    !anyNA(.y[c("stage_f", "habitat_f")])
)))

multivar_dat


## PCoA ####

pcoas_res <- multivar_dat %>%
  select(-c(ps, ps_clean)) %>%
  mutate(
    hell = map(mat, ~ vegdist(.x, method = "hellinger")),
    pcoa = map(hell, ~ wcmdscale(.x, eig = TRUE)),
    betadisp = map2(hell, meta, ~ betadisper(
      .x,
      group = paste(.y$stage, .y$habitat, sep = "_")
    ))
  )

names(pcoas_res$betadisp) <- pcoas_res$fraction

pcoa_fraction_f <- function(pcoa, meta, fr) {
  pcoa_scores <- vegan::scores(pcoa, display = "sites", tidy = TRUE) %>%
    left_join(meta, by = join_by(label == new_sample_code))

  p <- pcoa_scores %>%
    ggplot(aes(x = Dim1, y = Dim2)) +
    geom_point(aes(colour = habitat_f, shape = stage_f), alpha = 0.8, size = 5) +
    scale_colour_manual(values = set_names(hab_colors, hab_labels), name = "Habitat") +
    scale_shape_manual(
      values = stage_pch,
      labels = c("Pioneer", "Late"),
      name = "Stage"
    ) +
    labs(
      x = axlabs_PCoA(pcoa, 1),
      y = axlabs_PCoA(pcoa, 2),
      title = fr
    ) +
    guides(
      colour = guide_legend(
        override.aes = list(shape = 15, size = 6),
        nrow = 1, byrow = TRUE
      ),
      shape = guide_legend(nrow = 1, byrow = TRUE)
    ) +
    theme_jr +
    theme(
      legend.position = "bottom",
      legend.box = "horizontal",
      plot.title = element_text(face = "bold"),
      aspect.ratio = 1
    )
  return(p)
}

pcoa_plots <- pmap(
  list(pcoas_res$pcoa, pcoas_res$meta, pcoas_res$fraction),
  pcoa_fraction_f
)

pcoa_plots[[1]]


## PCoA by stage ####

ps_frac_hab <- list(
  subset_samples(ps_rf_list$`106um`, frac == "106um" & stage == "pioneer"),
  subset_samples(ps_rf_list$`500um`, frac == "500um" & stage == "pioneer"),
  subset_samples(ps_rf_list$SES, frac == "SES" & stage == "pioneer"),
  subset_samples(ps_rf_list$`106um`, frac == "106um" & stage == "mature"),
  subset_samples(ps_rf_list$`500um`, frac == "500um" & stage == "mature"),
  subset_samples(ps_rf_list$SES, frac == "SES" & stage == "mature")
)

frac_hab_dat <- tibble(
  fraction = rep(frac_labels, 2),
  stage = rep(stage_labels, each = 3),
  ps = ps_frac_hab
) %>%
  mutate(
    ps_clean = map(ps, ~ prune_taxa(taxa_sums(.x) > 0, .x)),
    mat = map(ps_clean, ~ otu_table(.x) %>% t() %>% as.data.frame()),
    meta = map(ps_clean, ~ sample_data(.x) %>% as_tibble() %>%
      mutate(
        stage_f = factor(stage, levels = stage_lev, labels = stage_labels),
        habitat_f = factor(habitat, levels = hab_lev, labels = hab_labels)
      )),
    tax = map(ps_clean, ~ tax_table(.x) %>% as_tibble())
  )

stopifnot(all(map2_lgl(
  frac_hab_dat$mat,
  frac_hab_dat$meta,
  ~ identical(rownames(.x), .y$new_sample_code) &&
    !anyNA(.y[c("stage_f", "habitat_f")])
)))

frac_hab_dat

pcoas_res_stages <- frac_hab_dat %>%
  select(-c(ps, ps_clean)) %>%
  mutate(
    hell = map(mat, ~ vegdist(.x, method = "hellinger")),
    pcoa = map(hell, ~ wcmdscale(.x, eig = TRUE))
  )

pcoa_stage_plots <- pmap(
  list(
    pcoas_res_stages$pcoa,
    pcoas_res_stages$meta,
    pcoas_res_stages$fraction
  ),
  pcoa_fraction_f
)

pcoa_stage_plots <- map2(
  pcoa_stage_plots,
  pcoas_res_stages$stage,
  ~ if (.y == "Mature") .x + scale_shape_manual(values = 17) else .x
)


## PCoA figure ####

strip_box_f <- function(label, fontsize = 18, fill = "grey95", colour = "black") {
  cowplot::ggdraw() +
    theme(plot.background = element_rect(fill = fill, colour = NA)) +
    cowplot::draw_label(
      label,
      fontface = "plain",
      size = fontsize,
      colour = colour,
      x = 0.5,
      y = 0.5
    )
}

column_strip_f <- function(label) {
  cowplot::ggdraw() +
    theme(plot.background = element_rect(fill = "grey99", colour = NA)) +
    cowplot::draw_label(
      label,
      fontface = "bold",
      size = 21,
      colour = "black",
      x = 0.58,
      y = 0.5
    )
}

legend_theme <- theme(
  legend.title = element_text(size = 16, face = "bold", colour = "grey65"),
  legend.text = element_text(size = 14, colour = "black"),
  legend.key.size = grid::unit(0.8, "cm")
)

axis_theme <- theme(
  axis.title.x = element_text(size = 13, face = "bold"),
  axis.title.y = element_text(size = 13, face = "bold"),
  axis.text.x = element_text(size = 10),
  axis.text.y = element_text(size = 10)
)

pcoa_plot_leg <- cowplot::get_legend(
  pcoa_plots[[1]] +
    legend_theme +
    theme(legend.position = "bottom")
)

pcoa_plots_noleg <- map(
  pcoa_plots,
  ~ .x + labs(title = NULL) + axis_theme + theme(legend.position = "none")
)

pcoa_stage_plots_noleg <- map(
  pcoa_stage_plots,
  ~ .x + labs(title = NULL) + axis_theme + theme(legend.position = "none")
)

titles_9plots <- cowplot::plot_grid(
  column_strip_f("Pioneer and Late"),
  column_strip_f("Pioneer"),
  column_strip_f("Late"),
  ncol = 3,
  align = "h",
  rel_widths = c(1, 1, 1)
)

row_106 <- cowplot::plot_grid(
  strip_box_f("106µm-500µm", fontsize = 15),
  cowplot::plot_grid(
    pcoa_plots_noleg[[1]],
    pcoa_stage_plots_noleg[[1]],
    pcoa_stage_plots_noleg[[4]],
    ncol = 3,
    align = "hv"
  ),
  ncol = 1,
  rel_heights = c(0.08, 1)
)

row_500 <- cowplot::plot_grid(
  strip_box_f("500µm-2000µm", fontsize = 15),
  cowplot::plot_grid(
    pcoa_plots_noleg[[2]],
    pcoa_stage_plots_noleg[[2]],
    pcoa_stage_plots_noleg[[5]],
    ncol = 3,
    align = "hv"
  ),
  ncol = 1,
  rel_heights = c(0.08, 1)
)

row_ses <- cowplot::plot_grid(
  strip_box_f("Sessile", fontsize = 15),
  cowplot::plot_grid(
    pcoa_plots_noleg[[3]],
    pcoa_stage_plots_noleg[[3]],
    pcoa_stage_plots_noleg[[6]],
    ncol = 3,
    align = "hv"
  ),
  ncol = 1,
  rel_heights = c(0.08, 1)
)

pcoa_9plots_final_plot <- cowplot::plot_grid(
  titles_9plots,
  cowplot::ggdraw(),
  row_106,
  row_500,
  row_ses,
  pcoa_plot_leg,
  ncol = 1,
  rel_heights = c(0.06, 0.03, 1, 1, 1, 0.08)
)

pcoa_9plots_final_plot

ggsave(
  file.path(project_root, "PCoA_9plots_fractions_R1-10_FINAL.png"),
  pcoa_9plots_final_plot,
  width = 24, height = 28, dpi = 300, scale = 0.5, bg = "white"
)


## PERMANOVA ####

perm_seed <- 128
n_perm <- 9999
n_perm_disp <- 999

# Marginal tests with permutation of residuals under a reduced model
# (unbalanced design). Interaction from the full model, main effects
# from the additive model. Hellinger distance is Euclidean, so no square
# root or Lingoes correction is applied.
permanova_f <- function(d, md) {
  fit_full <- dbrda(d ~ stage_f * habitat_f, data = md)
  fit_main <- dbrda(d ~ stage_f + habitat_f, data = md)
  set.seed(perm_seed)
  a_main <- anova(fit_main, by = "margin", model = "reduced", permutations = n_perm)
  set.seed(perm_seed)
  a_int <- anova(fit_full, by = "margin", model = "reduced", permutations = n_perm)
  rbind(
    cbind(as.data.frame(a_main)[c("stage_f", "habitat_f"), ], Df_residual = a_main["Residual", "Df"]),
    cbind(as.data.frame(a_int)["stage_f:habitat_f", ], Df_residual = a_int["Residual", "Df"])
  )
}

pcoas_res <- pcoas_res %>%
  mutate(
    permanova = map2(hell, meta, permanova_f)
  )

pcoas_res$permanova


## PERMDISP ####

permdisp_f <- function(x) {
  set.seed(perm_seed)
  permutest(x, permutations = n_perm_disp)
}

pcoas_res <- pcoas_res %>%
  mutate(
    permdisp = map(betadisp, permdisp_f)
  )

pcoas_res$permdisp

map(pcoas_res$betadisp, plot)
map(pcoas_res$betadisp, boxplot)

capture.output(
  print(pcoas_res$permanova),
  file = file.path(plots_dir, "Support_Documents", "Permanova_PCoA_fractions.txt")
)

capture.output(
  print(pcoas_res$permdisp),
  file = file.path(plots_dir, "Support_Documents", "Permdisp_PCoA_fractions.txt")
)


## supplementary table S3 ####

permanova_table <- pcoas_res$permanova %>%
  set_names(frac_lev) %>%
  imap_dfr(
    ~ as.data.frame(.x) %>%
      rownames_to_column("term") %>%
      mutate(fraction = .y)
  ) %>%
  filter(term %in% c("stage_f", "habitat_f", "stage_f:habitat_f")) %>%
  mutate(
    fraction = dplyr::recode(
      fraction,
      "106um" = "106-500 µm",
      "500um" = "500-2000 µm",
      "SES" = "Sessile"
    ),
    term = dplyr::recode(
      term,
      "stage_f" = "Stage",
      "habitat_f" = "Habitat",
      "stage_f:habitat_f" = "Stage x Habitat"
    )
  ) %>%
  select(fraction, term, Df, Df_residual, SumOfSqs, F, p_value = `Pr(>F)`) %>%
  mutate(
    F = round(F, 4),
    p_value = round(p_value, 4)
  )

permanova_table

write_excel_csv(
  permanova_table,
  file.path(project_root, "Supplementary_Table_PERMANOVA_ordination.csv")
)


## supplementary table S4 ####

permdisp_table <- pcoas_res$permdisp %>%
  set_names(frac_lev) %>%
  imap_dfr(
    ~ as.data.frame(.x$tab) %>%
      rownames_to_column("term") %>%
      filter(term == "Groups") %>%
      mutate(fraction = .y)
  ) %>%
  rename(
    SumOfSqs = `Sum Sq`,
    MeanSqs = `Mean Sq`,
    p_value = `Pr(>F)`
  ) %>%
  mutate(
    fraction = dplyr::recode(
      fraction,
      "106um" = "106-500 µm",
      "500um" = "500-2000 µm",
      "SES" = "Sessile"
    ),
    term = "Stage x Habitat dispersion"
  ) %>%
  select(fraction, term, Df, SumOfSqs, MeanSqs, F, p_value) %>%
  mutate(
    SumOfSqs = round(SumOfSqs, 5),
    MeanSqs = round(MeanSqs, 5),
    F = round(F, 4),
    p_value = round(p_value, 3)
  )

permdisp_table

write_excel_csv(
  permdisp_table,
  file.path(project_root, "Supplementary_Table_PERMDISP_ordination.csv")
)


## alpha diversity ####

ps_rarefied_full <- merge_phyloseq(ps_rf_list$`106um`, ps_rf_list$`500um`, ps_rf_list$SES)

alpha <- estimate_richness(
  ps_rarefied_full,
  measures = c("Observed", "Shannon", "Simpson", "Chao1")
)

# estimate_richness() can change sample names to syntactic R names.
sample_ids <- sample_names(ps_rarefied_full)
stopifnot(
  identical(rownames(alpha), sample_ids) ||
    identical(rownames(alpha), make.names(sample_ids, unique = TRUE))
)
rownames(alpha) <- sample_ids

alpha_meta <- data.frame(sample_data(ps_rarefied_full)) %>%
  mutate(
    stage_f = factor(stage, levels = stage_lev, labels = stage_labels),
    frac_f = factor(frac, levels = frac_lev, labels = frac_labels),
    habitat_f = factor(habitat, levels = hab_lev, labels = hab_labels)
  )

alpha_df <- alpha %>%
  rownames_to_column("new_sample_code") %>%
  left_join(alpha_meta, by = "new_sample_code")

stopifnot(
  identical(alpha_df$new_sample_code, sample_names(ps_rarefied_full)),
  !anyDuplicated(alpha_df$new_sample_code),
  !anyNA(alpha_df[c("Observed", "stage_f", "frac_f", "habitat_f")])
)

alpha_df
with(alpha_df, table(frac_f, habitat_f, stage_f))


## richness statistics ####

stats_s <- alpha_df %>%
  select(frac_f, stage, habitat_f, Observed) %>%
  nest(data = -c(frac_f, habitat_f))

median_test_f <- function(dat) {
  coin::median_test(
    Observed ~ stage,
    data = dat,
    distribution = "exact",
    conf.int = TRUE
  )
}

stats_s <- stats_s %>%
  mutate(
    med_test = map(data, median_test_f),
    Z = map_dbl(med_test, coin::statistic),
    p = map_dbl(med_test, coin::pvalue),
    mod = map(data, ~ lm(Observed ~ stage, data = .x))
  )

names(stats_s$med_test) <- paste(stats_s$frac_f, stats_s$habitat_f, sep = " -> ")

stats_s$med_test

map(stats_s$mod, car::leveneTest)
map(stats_s$mod, anova)

capture.output(
  print(stats_s$med_test),
  file = file.path(plots_dir, "Support_Documents", "S_Mood_median_test.txt")
)


## richness figure ####

p_alpha <- alpha_df %>%
  ggplot(aes(x = habitat_f, y = Observed, alpha = stage_f)) +
  geom_boxplot(
    aes(fill = habitat_f, group = interaction(habitat_f, stage_f)),
    position = position_dodge2(width = 0.75, preserve = "single"),
    width = 0.6, colour = "grey20", coef = 1e6
  ) +
  geom_point(
    aes(group = interaction(habitat_f, stage_f)),
    colour = "grey20",
    alpha = 0.5,
    position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.5)
  ) +
  facet_wrap(~ frac_f, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = set_names(hab_colors, hab_labels), name = "Habitat") +
  scale_alpha_manual(
    values = c(0.25, 0.85),
    labels = c("Pioneer", "Late"),
    name = "Stage"
  ) +
  labs(x = "Habitat", y = "Observed MOTU richness") +
  guides(
    fill = guide_legend(
      override.aes = list(alpha = 1, shape = 15, size = 6),
      order = 1
    ),
    alpha = guide_legend(override.aes = list(fill = "grey40"), order = 2)
  ) +
  theme_jr +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    plot.title = element_text(face = "bold"),
    panel.grid.major = element_blank(),
    strip.background = element_rect(fill = "grey97", colour = NA)
  )

alpha_sig_labels <- stats_s %>%
  filter(p < 0.05) %>%
  transmute(frac_f, habitat_f, label = "*") %>%
  left_join(
    alpha_df %>%
      group_by(frac_f) %>%
      summarise(
        y_pos = max(Observed, na.rm = TRUE) -
          0.025 * diff(range(Observed, na.rm = TRUE)),
        .groups = "drop"
      ),
    by = "frac_f"
  ) %>%
  mutate(
    y_pos = case_when(
      frac_f == "106µm-500µm" ~ y_pos + 20,
      TRUE ~ y_pos
    )
  )

p_alpha_final <- p_alpha +
  geom_text(
    data = alpha_sig_labels,
    aes(x = habitat_f, y = y_pos, label = label),
    inherit.aes = FALSE,
    size = 6,
    fontface = "bold"
  )

p_alpha_final

ggsave(
  file.path(plots_dir, "PAPER", "S_alpha_fractions_with_stats_v3.png"),
  p_alpha_final,
  width = 14, height = 20, dpi = 300, scale = 0.5, bg = "white"
)


## supplementary table S7 ####

alpha_medians_for_SM <- alpha_df %>%
  group_by(frac_f, habitat_f, stage_f) %>%
  summarise(
    n = n(),
    median_observed = median(Observed, na.rm = TRUE),
    mean_observed = mean(Observed, na.rm = TRUE),
    sd_observed = sd(Observed, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = stage_f,
    values_from = c(n, median_observed, mean_observed, sd_observed),
    names_sep = "_"
  )

alpha_median_tests_for_SM <- stats_s %>%
  transmute(
    fraction = frac_f,
    habitat = habitat_f,
    Z = Z,
    p_value = p
  ) %>%
  left_join(
    alpha_medians_for_SM,
    by = c("fraction" = "frac_f", "habitat" = "habitat_f")
  ) %>%
  mutate(
    median_change_Mature_minus_Pioneer =
      median_observed_Mature - median_observed_Pioneer,
    significance = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      p_value < 0.1 ~ ".",
      TRUE ~ "ns"
    ),
    Z = round(Z, 4),
    p_value = round(p_value, 4),
    mean_observed_Pioneer = round(mean_observed_Pioneer, 1),
    mean_observed_Mature = round(mean_observed_Mature, 1),
    sd_observed_Pioneer = round(sd_observed_Pioneer, 1),
    sd_observed_Mature = round(sd_observed_Mature, 1)
  )

alpha_median_tests_for_SM

alpha_median_tests_for_SM_compact <- alpha_median_tests_for_SM %>%
  transmute(
    Fraction = fraction,
    Habitat = habitat,
    `n P` = n_Pioneer,
    `n L` = n_Mature,
    `Median P` = median_observed_Pioneer,
    `Median L` = median_observed_Mature,
    `Median change (L - P)` = median_change_Mature_minus_Pioneer,
    Z = Z,
    p = p_value,
    Sig. = significance
  )

alpha_median_tests_for_SM_compact

write_excel_csv(
  alpha_median_tests_for_SM_compact,
  file.path(project_root, "Supplementary_Table_alpha_diversity_Brown_Mood_median_tests_COMPACT.csv")
)

capture.output(
  sessionInfo(),
  file = file.path(output_dir, "script4_sessionInfo.txt")
)
