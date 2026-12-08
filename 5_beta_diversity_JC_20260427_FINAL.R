
## C1P1 - beta diversity and community composition ####

library(betapart)
library(ade4)
library(adespatial)
library(microshades)
library(indicspecies)
library(ggtern)
library(eulerr)
library(grid)
library(gridExtra)

conflicts_prefer(
  ggplot2::ggsave,
  ggplot2::aes,
  phyloseq::transform_sample_counts,
  ggtern::grid.arrange
)

# theme for ternary plots
theme_tern_JR <- theme(
  tern.axis.arrow.text=element_text(size = 10),
  tern.axis.text.T = ggtext::element_markdown(size = 6, face = "bold", angle = 0),
  tern.axis.text.L = ggtext::element_markdown(size = 6, face = "italic", angle = 60),
  tern.axis.text.R = ggtext::element_markdown(size = 6, angle = -60),
  tern.axis.line.T = element_line(colour="gray40", linewidth = 0.4),
  tern.axis.line.R = element_line(colour="gray40", linewidth = 0.4),
  tern.axis.line.L = element_line(colour="gray40", linewidth = 0.4),
  tern.axis.arrow.sep = 0.1,
  tern.axis.arrow = element_line(colour = "gray40", linewidth = 0.5),
  tern.panel.background = element_rect(fill = "gray99"),
  tern.panel.grid.major = element_line(colour = "gray95"),
  tern.panel.grid.minor = element_line(colour = "gray95"),
  legend.key = element_rect(fill = "transparent")
)

# beta diversity ####

## rarefied data
set.seed(1024)
beta_fraction_res <- multivar_dat %>%
  select(-c(ps, ps_clean, tax)) %>%
  mutate(
    pa_mat = map(mat, ~decostand(.x, method = "pa")),
    core = map(pa_mat, betapart.core),
    jac = map(pa_mat, ~ 1 - betadiver(.x, "j")),
    jac_part = map(pa_mat, ~ beta.pair(.x, "jac")),
    jac_mult = map(pa_mat, ~ beta.multi(.x, index.family = "jaccard")),
    pod_jac = map(pa_mat, ~ beta.div.comp(.x, coef = "J")), # Podani Jaccard
    bas_jac = map(pa_mat, ~ beta.div.comp(.x, coef = "BJ")),
    lcbd = map(pa_mat, ~ beta.div(.x, method = "hellinger")) # presence-absence input
  )

beta_fraction_res

beta_decomposition_f <- function(beta_ob, metadata, sim = TRUE, meta_sel){
  repl_m <- otuSummary::matrixConvert(beta_ob$repl, colname = c("A", "B", "repl"))
  rich_m <- otuSummary::matrixConvert(beta_ob$rich, colname = c("A", "B", "rich"))
  beta_m <- if(isTRUE(sim)){
    otuSummary::matrixConvert(1-beta_ob$D, colname = c("A", "B", "jac"))
  } else {
    otuSummary::matrixConvert(beta_ob$D, colname = c("A", "B", "jac"))
  }
  res <- merge(merge(beta_m, repl_m), rich_m) %>%
  left_join(metadata %>% select(all_of(meta_sel)), by = join_by("A" == "new_sample_code")) %>%
  left_join(metadata %>% select(all_of(meta_sel)), by = join_by("B" == "new_sample_code"))
  return(res)
}

# colours for the habitat heterogeneity (pairs of habitats!)
habhet_col <- colorspace::sequential_hcl(4, palette = "Blues 3")[1:3]
colorspace::swatchplot(habhet_col)

habcomb_lev <- c(hab_labels, c("TR", "TC", "RC"))
habcomb_col <- c(hab_colors, habhet_col)
colorspace::swatchplot(habcomb_col)

# classifier function for the beta diversity decomposition
betad_class_f <- function(x){
  classdf <- x %>%
    mutate(
      stage_comp = case_when(stage_f.x == stage_f.y ~ "same_S", stage_f.x != stage_f.y ~ "dif_S"),
      hab_comp = case_when(habitat_f.x == habitat_f.y ~ "same_H", habitat_f.x != habitat_f.y ~ "dif_H"),
      hab_fct = factor(paste0(habitat_f.x, habitat_f.y)),
      hab_fct = fct_collapse(
        hab_fct,
        Turf = "TurfTurf",
        Rubble = "RubbleRubble",
        Coral = "CoralCoral",
        TR = c("RubbleTurf", "TurfRubble"),
        TC = c("TurfCoral", "CoralTurf"),
        RC = c("RubbleCoral", "CoralRubble")
        ),
      hab_fct = factor(hab_fct, levels = habcomb_lev)
    )
  return(classdf)
}

betad_decomp <- beta_fraction_res %>%
  select(fraction, pod_jac, meta) %>%
  mutate(
    decomposed = map2(pod_jac, meta, ~beta_decomposition_f(.x, .y, sim = TRUE, meta_sel = c("new_sample_code", "stage_f", "habitat_f"))),
    classified = map(decomposed, betad_class_f)
  )

# group pairwise comparisons by stage and habitat
beta_mcomp_f <- function(x){
  res <- x %>%
  nest(data = -c(stage_comp, hab_comp)) %>%
  mutate(labels = case_when(
    stage_comp == "dif_S" & hab_comp == "dif_H" ~ "Confounded",
    stage_comp == "dif_S" & hab_comp == "same_H" ~ "Succession",
    stage_comp == "same_S" & hab_comp == "dif_H" ~ "Habitat heterogeneity",
    stage_comp == "same_S" & hab_comp == "same_H" ~ "Intra habitat"
  )) %>%
  relocate(labels, .before = 1)
  names(res$data) <- res$labels
  return(res)
}

# component-wise medians
beta_mcomp_med_hhet_f <- function(x){
  res <- x %>%
  group_by(stage_comp, hab_comp, stage_f.x, hab_fct) %>%
  select(stage_comp, jac, rich, repl, hab_comp) %>%
  summarise(
    centroid.sim = median(jac),
    centroid.rich = median(rich),
    centroid.repl = median(repl),
    .groups = "drop"
  ) %>%
  nest(data = -c(stage_comp, hab_comp)) %>%
  mutate(labels = case_when(
    stage_comp == "dif_S" & hab_comp == "dif_H" ~ "Confounded",
    stage_comp == "dif_S" & hab_comp == "same_H" ~ "Succession",
    stage_comp == "same_S" & hab_comp == "dif_H" ~ "Habitat heterogeneity",
    stage_comp == "same_S" & hab_comp == "same_H" ~ "Intra habitat"
  )) %>%
  relocate(labels, .before = 1)
  names(res$data) <- res$labels
  return(res)
}

# succession
beta_succ_plot_f <- function(dat, med){
  plot <- dat %>%
  ggtern(ggtern::aes(y = jac, z = repl, x = rich)) +
    geom_point(ggtern::aes(colour = habitat_f.x),
               shape = 15, size = 2, alpha = 0.15) +
  geom_crosshair_tern(data = med, ggtern::aes(y = centroid.sim, z = centroid.repl, x = centroid.rich, colour = hab_fct), show.legend = FALSE) +
  geom_point(data = med, ggtern::aes(y = centroid.sim, z = centroid.repl, x = centroid.rich,  colour = hab_fct), shape = 15, size = 5.5) +
  tern_limit(T = 0.5, L = 0.5, R = 1) +
  Tlab(NULL) + Llab(NULL) + Rlab(NULL) +
  Tarrowlab("Similarity (Jaccard)") + Larrowlab("Richness difference") + Rarrowlab("Replacement") +
  scale_colour_manual(values = set_names(hab_colors, hab_labels), name = "Habitat") +
  guides(shape = guide_legend(order = 1, nrow = 1, position = "bottom"), colour = guide_legend(order = 2, nrow = 1, position = "bottom")) +
  theme_hidetitles() +
  theme_showarrows() +
  theme_tern_JR +
  theme(legend.box = "vertical", legend.box.just = "bottom") +
  theme_nogrid_minor()
  return(plot)
}

# habitat heterogeneity
beta_hhet_plot_f <- function(dat, med){
  plot <- dat %>%
  ggtern(ggtern::aes(y = jac, z = repl, x = rich)) +
    geom_point(ggtern::aes(shape = stage_f.x, colour = hab_fct),
               size = 2, alpha = 0.15) +
  geom_crosshair_tern(data = med, ggtern::aes(y = centroid.sim, z = centroid.repl, x = centroid.rich, colour = hab_fct), show.legend = FALSE) +
  geom_point(data = med, ggplot2::aes(y = centroid.sim, z = centroid.repl, x = centroid.rich, shape = stage_f.x, colour = hab_fct), size = 5.5) +
  Tlab(NULL) + Llab(NULL) + Rlab(NULL) +
  tern_limit(T = 0.6, L = 0.6, R = 1) +
  Tarrowlab("Similarity (Jaccard)") + Larrowlab("Richness difference") + Rarrowlab("Replacement") +
    scale_shape_manual(
      values = stage_pch,
      labels = c("Pioneer", "Late"),
      name = "Stage"
    ) +
  scale_colour_manual(values = set_names(habhet_col, c("TR", "TC", "RC")), name = "Habitat pairing") +
  guides(shape = guide_legend(order = 1, nrow = 1, position = "bottom"), colour = guide_legend(order = 2, nrow = 1, position = "bottom")) +
  theme_hidetitles() +
  theme_showarrows() +
  theme_tern_JR +
  theme(legend.box = "vertical", legend.box.just = "center",
        legend.box.margin = margin(t = 0, b = 0, l = 0, r = 0, unit = "pt"),
        legend.margin = margin(t = 1, b = 1, l = 1, r = 1, unit = "pt"),
        legend.text = element_text(margin = margin(t = 1, b = 1, l = 1, r = 1, unit = "pt")),
        legend.title = element_text(margin = margin(t = 1, b = 1, l = 1, r = 1, unit = "pt")),
        legend.spacing.y = unit(1, "pt")
  ) +
  theme_nogrid_minor()
  return(plot)
}

### Ternary plot ####

# calculate the data for the ternary plots
beta_part_components <- betad_decomp %>%
  select(fraction, classified) %>%
  mutate(
    components = map(classified, beta_mcomp_f),
    grp_med = map(classified, beta_mcomp_med_hhet_f),
    succ_p = map2(components, grp_med, ~ beta_succ_plot_f(.x$data$Succession, .y$data$Succession)),
    hhet_p = map2(components, grp_med, ~ beta_hhet_plot_f(.x$data$`Habitat heterogeneity`, .y$data$`Habitat heterogeneity`))
  )

# create fraction titles to be added manually
fraction_titles_grid_lst <- map(
  c("106–500 µm", "500–2000 µm", "Sessile"),
  ~gridtext::textbox_grob(
  text = .x,
  width = unit(1, "npc"),
  padding = unit(c(10, 5, 10, 10), "pt"), # top, right, bottom, left
  gp = gpar(fontsize = 12, fontface = "bold", col = "grey50", fill = "grey90"),
  hjust = 0, vjust = 0.5, halign = 0
)
)
names(fraction_titles_grid_lst) <- frac_lev

# create the grid bars for the succession and habitat heterogeneity plots
betapartition_text <- c("Succession", "Habitat heterogeneity")
betapartion_titles_grid_lst <- map(betapartition_text, ~gridtext::textbox_grob(
  text = .x,
  width = unit(0.95, "npc"),
  height = unit(2, "lines"),
  padding = unit(c(5, 5, 5, 5), "pt"), # top, right, bottom, left
  gp = gpar(fontsize = 14, fontface = "bold", col = "black"),
  box_gp = gpar(col = NA, fill = "grey95"),
  halign = 0.5, valign = 0.5
)
)

beta_titles <- cowplot::plot_grid(plotlist = betapartion_titles_grid_lst, ncol = 2, rel_widths = c(1, 1), align = "v", vjust = 0)

# creating the legend
succ_leg <- cowplot::get_legend(beta_part_components$succ_p[[1]])
hhet_leg <- cowplot::get_legend(beta_part_components$hhet_p[[1]])
ternary_leg <- cowplot::plot_grid(succ_leg, hhet_leg, ncol = 2, rel_widths = c(1, 1), align = "v", vjust = 0)

# remove legend from all plots
beta_succ_p_noleg <- map(beta_part_components$succ_p,
  ~ .x + theme(legend.position = "none") + tern_limit(T = 1, L = 1, R = 1))
beta_hhet_p_noleg <- map(beta_part_components$hhet_p,
  ~ .x + theme(legend.position = "none") + tern_limit(T = 1, L = 1, R = 1))

# create the plot for each fraction (horizontally)
beta_frac_plots <- map2(beta_succ_p_noleg, beta_hhet_p_noleg, ~ grid.arrange(.x, .y, ncol = 2, widths = c(1, 1)) )

beta_p_lst <- list(beta_titles, fraction_titles_grid_lst[[1]], beta_frac_plots[[1]], fraction_titles_grid_lst[[2]], beta_frac_plots[[2]], fraction_titles_grid_lst[[3]], beta_frac_plots[[3]], ternary_leg)
beta_p_h <- c(2, rep(c(1, 8), 3), 3) # 2+27+3 = 32

# creating the layout
ternary_plot_final <- grid.arrange(grobs = beta_p_lst, ncol = 1, heights = beta_p_h)

# saving the plot
ggplot2::ggsave(filename = file.path(project_root, "TARMS_beta_ternary_all.png"), plot = ternary_plot_final, width = 14, height = 24, units = "cm", bg = "white")

## Beta-partition summaries ####

beta_ternary_dat <- beta_part_components %>%
  select(fraction, components) %>%
  mutate(
    succession = map(components, ~ .x$data$Succession),
    habitat_heterogeneity = map(components, ~ .x$data$`Habitat heterogeneity`)
  ) %>%
  select(fraction, succession, habitat_heterogeneity) %>%
  pivot_longer(
    cols = c(succession, habitat_heterogeneity),
    names_to = "contrast",
    values_to = "data"
  ) %>%
  unnest(data) %>%
  mutate(
    contrast = recode(
      contrast,
      succession = "Succession",
      habitat_heterogeneity = "Habitat heterogeneity"
    ),
    replacement_gt_richness = repl > rich
  )

# median contribution of each beta-diversity component
beta_ternary_summary <- beta_ternary_dat %>%
  group_by(fraction, contrast) %>%
  summarise(
    n_pairs = n(),
    similarity_median = median(jac, na.rm = TRUE),
    replacement_median = median(repl, na.rm = TRUE),
    richness_difference_median = median(rich, na.rm = TRUE),
    replacement_minus_richness_median = median(repl - rich, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    across(
      c(similarity_median, replacement_median, richness_difference_median,
        replacement_minus_richness_median),
      ~ round(.x * 100, 1)
    )
  )

beta_ternary_summary

# pairwise comparisons share samples.
dir.create(file.path(plots_dir, "Support_Documents"), recursive = TRUE, showWarnings = FALSE)

readr::write_excel_csv(
  beta_ternary_summary,
  file.path(plots_dir, "Support_Documents", "Beta_partition_ternary_summary.csv")
)

# succession within habitats
beta_succession_by_habitat <- beta_ternary_dat %>%
  filter(contrast == "Succession") %>%
  group_by(fraction, hab_fct) %>%
  summarise(
    n_pairs = n(),
    similarity_median = round(median(jac, na.rm = TRUE) * 100, 1),
    replacement_median = round(median(repl, na.rm = TRUE) * 100, 1),
    richness_difference_median = round(median(rich, na.rm = TRUE) * 100, 1),
    replacement_minus_richness_median = round(median(repl - rich, na.rm = TRUE) * 100, 1),
    .groups = "drop"
  ) %>%
  arrange(fraction, hab_fct)

beta_succession_by_habitat

# Taxonomy ####

# reuse the merged rarefied data from Script 4; taxonomy is assigned upstream.
ps_106 <- ps_rarefied_full

# relative sequence counts within samples
ps_106_rp <- transform_sample_counts(ps_106, function(x) x / sum(x))

# merge all replicates
ps_106_rp <- ps_106_rp %>%
  microViz::ps_mutate(
    frac_stg_hab = paste(frac, stage, habitat, sep = "_")
  )

merged_ps_106 <- merge_samples(ps_106_rp, "frac_stg_hab")

sample_data(merged_ps_106)

# fix the factors
merged_ps_106 <- merged_ps_106 %>%
  microViz::ps_mutate(
    frac_f = factor(frac, levels = 1:3, labels = frac_labels),
    stage_f = factor(stage, levels = 1:2, labels = stage_labels),
    habitat_f = factor(habitat, levels = 1:3, labels = hab_labels)
  )

# agglomerate and normalize the phyloseq object, and set to dataframe
taxsubgrp <- "Order"

coi_i_mdf_prep <- prep_mdf(merged_ps_106, subgroup_level = taxsubgrp) # remove_na = TRUE

# generate a color object for the specified data
coi_i_color_objs <- create_color_dfs(coi_i_mdf_prep, selected_groups = c("Arthropoda", "Annelida", "Porifera", "Cnidaria", "Bryozoa"), top_n_subgroups = 4, subgroup_level = taxsubgrp, cvd = TRUE)

# Extract
coi_i_mdf <- coi_i_color_objs$mdf
# change sample labels
coi_i_mdf <- coi_i_mdf %>%
  mutate(
    Sample = stage_f
  )

coi_i_cdf <- coi_i_color_objs$cdf

plot_microshades(coi_i_color_objs$mdf, coi_i_color_objs$cdf, group_label = glue::glue('Phylum - {taxsubgrp}'))

coi_i_color_objs_new <- extend_group(coi_i_mdf, coi_i_cdf, "Phylum", taxsubgrp, group_name = "Arthropoda", existing_palette = "micro_cvd_green", new_palette = "micro_green", n_add = 5)
coi_i_color_objs_new <- reorder_samples_by(coi_i_color_objs_new$mdf, coi_i_color_objs_new$cdf)
coi_i_color_objs_new$mdf <- coi_i_color_objs_new$mdf %>%
  mutate(habitat_facet = factor(habitat_f, levels = hab_labels,
                                labels = paste0(str_replace(hab_img, "25", "50"), "<br>**", hab_lev, "**")))

# display Chordata-Aplousobranchia when present in the upstream taxonomy.
asc_hex <- "#9D00FF"
asc_rows <- with(
  coi_i_color_objs_new$mdf,
  !is.na(Phylum) & !is.na(Order) &
    Phylum == "Chordata" & Order == "Aplousobranchia"
)

if (any(asc_rows)) {
  if (!"Chordata-Aplousobranchia" %in% coi_i_color_objs_new$cdf$group) {
    coi_i_color_objs_new$cdf <- bind_rows(
      coi_i_color_objs_new$cdf,
      tibble(
        Top_Phylum = "Chordata",
        Top_Order = "Aplousobranchia",
        group = "Chordata-Aplousobranchia",
        hex = asc_hex
      )
    )
  }

  asc_hex <- as.character(coi_i_color_objs_new$cdf$hex[
    match("Chordata-Aplousobranchia", coi_i_color_objs_new$cdf$group)
  ])

  # microshades' mdf has no hex column
  if (!"hex" %in% names(coi_i_color_objs_new$mdf)) coi_i_color_objs_new$mdf$hex <- NA_character_
  coi_i_color_objs_new$mdf <- coi_i_color_objs_new$mdf %>%
    mutate(
      across(c(Top_Phylum, Top_Order, group, hex), as.character),
      Top_Phylum = if_else(asc_rows, "Chordata", Top_Phylum),
      Top_Order = if_else(asc_rows, "Aplousobranchia", Top_Order),
      group = if_else(asc_rows, "Chordata-Aplousobranchia", group),
      hex = if_else(asc_rows, asc_hex, hex),
      group = factor(group, levels = coi_i_color_objs_new$cdf$group),
      Top_Phylum = factor(Top_Phylum)
    )
}

# keep all Chordata in one legend block:
# Aplousobranchia, Gobiiformes and the remaining Chordata; Nudibranchia,
# Amphilepidida and other minor phyla stay in "Other".
chd_named <- c("Aplousobranchia", "Gobiiformes")
chd_hex <- c(Aplousobranchia = asc_hex, Gobiiformes = "#C77DFF", Other = "#E8D1FF")
chd_rows <- with(coi_i_color_objs_new$mdf, !is.na(Phylum) & Phylum == "Chordata")

if (any(chd_rows)) {
  if (!"hex" %in% names(coi_i_color_objs_new$mdf)) coi_i_color_objs_new$mdf$hex <- NA_character_
  chd_ord <- with(coi_i_color_objs_new$mdf,
                  if_else(!is.na(Order) & Order %in% chd_named, Order, "Other"))
  chd_ord[!chd_rows] <- NA_character_
  chd_present <- intersect(c(chd_named, "Other"), unique(chd_ord[chd_rows]))
  chd_cdf <- tibble(
    Top_Phylum = "Chordata",
    Top_Order = chd_present,
    group = paste0("Chordata-", chd_present),
    hex = unname(chd_hex[chd_present])
  )

  coi_i_color_objs_new$mdf <- coi_i_color_objs_new$mdf %>%
    mutate(
      across(c(Top_Phylum, Top_Order, group, hex), as.character),
      Top_Phylum = if_else(chd_rows, "Chordata", Top_Phylum),
      Top_Order = if_else(chd_rows, chd_ord, Top_Order),
      group = if_else(chd_rows, paste0("Chordata-", chd_ord), group),
      hex = if_else(chd_rows, unname(chd_hex[chd_ord]), hex)
    )

  # drop the Chordata entries made above and any "Other" entry left empty (Other-Gobiiformes)
  chd_used <- unique(as.character(coi_i_color_objs_new$mdf$group))
  coi_i_color_objs_new$cdf <- coi_i_color_objs_new$cdf %>%
    mutate(across(c(Top_Phylum, Top_Order, group, hex), as.character)) %>%
    filter(Top_Phylum != "Chordata", Top_Phylum != "Other" | group %in% chd_used) %>%
    bind_rows(chd_cdf)

  coi_i_color_objs_new$mdf <- coi_i_color_objs_new$mdf %>%
    mutate(
      group = factor(group, levels = coi_i_color_objs_new$cdf$group),
      Top_Phylum = factor(Top_Phylum)
    )

  stopifnot(
    !anyDuplicated(coi_i_color_objs_new$cdf$group),
    all(!chd_rows | as.character(coi_i_color_objs_new$mdf$Top_Phylum) == "Chordata"),
    !any(grepl("Gobiiformes", coi_i_color_objs_new$cdf$group[coi_i_color_objs_new$cdf$Top_Phylum == "Other"]))
  )
}

# alphabetical phylum legend; Other last
fig5_legend_cdf <- coi_i_color_objs_new$cdf %>%
  dplyr::mutate(
    .phylum_order = match(
      as.character(Top_Phylum),
      c(
        sort(setdiff(unique(as.character(Top_Phylum)), "Other")),
        "Other"
      )
    )
  ) %>%
  dplyr::arrange(.phylum_order) %>%
  dplyr::select(-.phylum_order)

# match the bar order to the legend

fig5_plot_mdf <- coi_i_color_objs_new$mdf

fig5_group_order <- as.character(fig5_legend_cdf$group)

stopifnot(!anyDuplicated(fig5_group_order),
          all(na.omit(as.character(fig5_plot_mdf$group)) %in% fig5_group_order))

fig5_plot_mdf$group <- factor(
  as.character(fig5_plot_mdf$group),
  levels = fig5_group_order
)

coi_i_taxplot_legend <- custom_legend(
  fig5_plot_mdf,
  fig5_legend_cdf,
  subgroup_level = taxsubgrp,
  legend_key_size = 0.65,
  legend_text_size = 8
)

# plot using the custom legend
coi_i_taxplot <- plot_microshades(fig5_plot_mdf, fig5_legend_cdf) + # plot_microshades
  facet_grid(frac_f ~ habitat_facet, scales = "free", space = "free", drop = TRUE) +
  labs(x = NULL, y = "Relative counts (%)") +
  scale_x_discrete(
    labels = function(x) ifelse(x == "Mature", "Late", x)
  ) +
  scale_y_continuous(labels = scales::percent, expand = expansion(0)) +
  theme_jr +
  theme(
    panel.spacing.x = unit(2, "lines"),
    panel.spacing.y = unit(1, "lines"),
    strip.text.x = ggtext::element_markdown(),
    strip.background.x = element_rect(fill = "white", colour = "white"),
    strip.background.y = element_rect(fill = "grey99", colour = "grey99"),
    legend.position = "none"
  )

# output the plot and custom legend
coi_i_taxplot_f <- cowplot::plot_grid(coi_i_taxplot, coi_i_taxplot_legend, align = "hv", axis = "bt", rel_widths = c(16,4))
coi_i_taxplot_f

ggplot2::ggsave(
  filename = file.path(project_root, "TARMS_taxplot_all_R2_10_PROVISIONAL_display_test.png"),
  plot = coi_i_taxplot_f,
  width = 14,
  height = 18,
  dpi = 300,
  units = "cm",
  scale = 1.6,
  bg = "white"
)

coi_i_taxplots_stats <- coi_i_color_objs_new$mdf %>%
  complete(group, nesting(frac_f, stage_f, habitat_f), fill = list(Abundance = 0)) %>% # to make sure that zeros are included for the mean and median!
  group_by(frac_f, stage_f, habitat_f, group, Sample) %>%
  summarize(Abundance = sum(Abundance), notus = length(unique(OTU))) %>%
  group_by(frac_f, stage_f, habitat_f, group) %>%
  summarize(mean = mean(Abundance), median = median(Abundance), avgotus = mean(notus), n = n(), min = min(Abundance), max = max(Abundance)) %>%
  arrange(frac_f, stage_f, habitat_f)

## Contributions ####

tmp <- expand_grid(stage_labels, hab_labels)
stghab_lev <- paste(tmp$stage_labels, tmp$hab_labels, sep = " - ")

tax_cdf_lev <- coi_i_color_objs_new$cdf$group
tax_cdf_col <- coi_i_color_objs_new$cdf$hex
names(tax_cdf_col) <- tax_cdf_lev

phyord_str_f <- function(x) {
  phy <- stringr::str_extract(x, "^[^-]+")
  ord <- stringr::str_replace(x, "^[^-]+-", "")

  glue::glue(
    "<span style='color:LightSlateGray;font-size:9pt'>{phy}</span> - ",
    "<span style='font-size:12pt;font-face:bold'>{ord}</span>"
  )
}

# relative sequence counts by sample
taxcontrib_dat_f <- function(psfile){
  tmp_ps <- phyloseq::transform_sample_counts(psfile, function(x) x / sum(x))
  tmp_mdf <- prep_mdf(tmp_ps, subgroup_level = taxsubgrp)
  dat <- tmp_mdf %>% mutate(Order = ifelse(is.na(Order) | Order %in% c("no-match", ""), "Unknown", Order)) %>%
    left_join(coi_i_color_objs_new$mdf %>% select(Phylum, Order, Top_Phylum, Top_Order, group), join_by(Phylum, Order), multiple = "any") %>%
    mutate(
      group = factor(group, levels = tax_cdf_lev),
      stage_f = factor(stage, levels = stage_lev, labels = stage_labels),
      habitat_f = factor(habitat, levels = hab_lev, labels = hab_labels)
    ) %>%
    complete(group, nesting(stage_f, Sample, habitat_f), fill = list(Abundance = 0)) %>%
    group_by(group, stage_f, habitat_f, Sample) %>%
    summarize(Abundance = sum(Abundance), n = n()) %>%
    mutate(
      topf = factor(group, levels = tax_cdf_lev)
    )

  top10 <- dat %>%
    group_by(group) %>%
    summarize(sum = sum(Abundance)) %>%
    slice_max(sum, n = 10) %>%
    pluck("group") %>% as.character()

  dat <- dat %>%
    filter(group %in% top10) %>%
    mutate(group = factor(group, levels = top10, labels = phyord_str_f(top10)))

  return(dat)
}

# function to create the plots
taxcontrib_p_f <- function(dat){
  p <- dat %>%
    ggplot(aes(x = habitat_f, y = Abundance, alpha = stage_f)) +
    geom_boxplot(aes(fill = topf), width = 0.8, colour = "grey20", coef = 1e6, position = position_dodge(width = 0.9), show.legend = FALSE) +
    geom_point(position = position_jitterdodge(dodge.width = 0.85), size = 2, colour = "grey50") +
    coord_flip() +
    facet_wrap(~ group, ncol = 2, scales = "free_x") +
    labs(x = NULL, y = "Relative abundance") +
    scale_x_discrete(name = NULL, labels = hab_img) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.1)), labels = scales::label_percent()) +
    scale_fill_manual(values = tax_cdf_col, name = "Phylum - Order") +
    scale_alpha_manual(
      values = c(0.2, 1),
      labels = c("Pioneer", "Late"),
      name = "Succession stage"
    ) +
    theme_jr +
    #guides(alpha = guide_legend(override.aes = list(size = 10, fill = "grey"))) +
    theme(panel.spacing.x = grid::unit(0.8, "cm"),
          legend.position = "bottom", strip.text = ggtext::element_markdown(), axis.text.y.left = ggtext::element_markdown(), plot.caption = ggtext::element_markdown(hjust = 0, colour = "grey50", size = 7), legend.box = "vertical", legend.spacing.y = unit(1, "mm"))
  return(p)
}

### all at once ####

taxcont_dat <- map(ps_rf_list, taxcontrib_dat_f)

taxcont_p <- map(taxcont_dat, taxcontrib_p_f) %>% set_names(frac_lev)

## SUPPLEMENTARY FIGURE S4 - PANEL LABELS ####

s4_titles <- c(
  "106um" = "A) 106-500 µm fraction",
  "500um" = "B) 500-2000 µm fraction",
  "SES" = "C) Sessile fraction"
)

taxcont_p <- purrr::imap(
  taxcont_p,
  ~ .x +
    ggplot2::labs(title = s4_titles[[.y]]) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        size = 13,
        hjust = 0,
        margin = ggplot2::margin(b = 8, unit = "pt")
      )
    )
)

purrr::imap(
  taxcont_p,
  \(x, idx) ggplot2::ggsave(
    filename = file.path(project_root, paste0(
      "TARMS_taxa_contrib_", idx, "_R2_10_FINAL_CANDIDATE.png"
    )),
    plot = x,
    width = 20,
    height = 28,
    dpi = 300,
    scale = 1,
    units = "cm",
    bg = "white"
  )
)

## S4 - Vector PDF exports ####

purrr::imap(
  taxcont_p,
  \(x, idx) ggplot2::ggsave(
    filename = file.path(project_root, paste0(
      "TARMS_taxa_contrib_", idx, "_R2_10_FINAL_CANDIDATE.pdf"
    )),
    plot = x,
    width = 20,
    height = 28,
    units = "cm",
    bg = "white"
  )
)

## Taxonomic composition summaries ####

taxplot_values <- coi_i_color_objs_new$mdf %>%
  group_by(frac_f, habitat_f, stage_f, Top_Phylum, Top_Order, group) %>%
  summarise(
    rel_count = sum(Abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(frac_f, habitat_f, stage_f) %>%
  mutate(
    rel_percent = 100 * rel_count / sum(rel_count, na.rm = TRUE)
  ) %>%
  ungroup() %>%
  arrange(frac_f, habitat_f, stage_f, desc(rel_percent))

taxplot_values

## Phylum-level summary for Figure 5 ####

taxplot_phylum_values <- coi_i_color_objs_new$mdf %>%
  group_by(frac_f, habitat_f, stage_f, Top_Phylum) %>%
  summarise(
    rel_count = sum(Abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(frac_f, habitat_f, stage_f) %>%
  mutate(
    rel_percent = 100 * rel_count / sum(rel_count, na.rm = TRUE)
  ) %>%
  ungroup() %>%
  arrange(frac_f, habitat_f, stage_f, desc(rel_percent))

taxplot_phylum_values

# check the sessile Porifera and Chordata values.

taxplot_phylum_values %>%
  filter(
    frac_f == "Sessile",
    Top_Phylum %in% c("Porifera", "Chordata")
  ) %>%
  select(
    frac_f, habitat_f, stage_f,
    Top_Phylum, rel_percent
  ) %>%
  arrange(habitat_f, stage_f, Top_Phylum) %>%
  print(n = Inf)

taxplot_phylum_values %>%
  group_by(frac_f, habitat_f, stage_f) %>%
  summarise(total = sum(rel_percent), .groups = "drop")

## pioneer vs mature changes by phylum ####

taxplot_phylum_change <- taxplot_phylum_values %>%
  select(frac_f, habitat_f, stage_f, Top_Phylum, rel_percent) %>%
  pivot_wider(
    names_from = stage_f,
    values_from = rel_percent,
    values_fill = 0
  ) %>%
  mutate(
    mature_minus_pioneer = Mature - Pioneer
  ) %>%
  arrange(frac_f, habitat_f, desc(abs(mature_minus_pioneer)))

taxplot_phylum_change

readr::write_excel_csv(
  taxplot_phylum_values,
  file = file.path(project_root, "Figure5_taxplot_phylum_values_R2_10_PROVISIONAL.csv")
)

readr::write_excel_csv(
  taxplot_phylum_change,
  file = file.path(project_root, "Figure5_taxplot_phylum_pioneer_late_change_R2_10_PROVISIONAL.csv")
)

# Euler ####

venn_jc <- function(mat, factor){
  dfac <- droplevels(factor)
  g <- levels(dfac) # levels(factor)
  venn_list <- map(g, ~ which(colSums(mat[dfac == .x, , drop = FALSE]) >= 1))
  set_names(venn_list, g)
}

# define colours
eulerr_options(
  fills = list(alpha = 0.5),
  labels = list(col = "black", alpha = 1, fontsize = 11, fontface = 2, fontfamily = "sans"),
  quantities = list(col = "black", alpha = 0.7, fontsize = 8, fontface = 1, fontfamily = "sans")
)

edge_col <- "black"
euler_hab_fcol <- colorspace::adjust_transparency(hab_colors, alpha = 0.5)

# euler habitat
frac_hab_dat$ps[[2]]
frac_hab_dat$ps_clean[[2]]

fracstg_euler_dat <- map2(frac_hab_dat$mat, frac_hab_dat$meta, ~venn_jc(.x, .y$`habitat_f`))

fracstg_euler_dat[[1]]

set.seed(1024)
fracstg_euler_res <- map(fracstg_euler_dat, ~euler(.x, shape = "circle", by = "list", control = list(extraopt_threshold = 0)) )

# counts and percentages for the seven disjoint regions

fracstg_eulerplots <- purrr::map(fracstg_euler_res, function(fit) {

  counts <- as.numeric(fit$original.values)

  euler_labels <- sprintf(
    "%d\n(%.1f%%)",
    as.integer(round(counts)),
    100 * counts / sum(counts)
  )

  plot(
    fit,
    quantities = list(
      labels = euler_labels,
      fontsize = 8,
      lineheight = 0.95
    ),
    fills = euler_hab_fcol,
    edges = hab_colors
  )
})

# final plot
# create the grid bars for the Pioneer and Mature plots
eu_stage_text <- c("Pioneer", "Late")
eu_titles_grid_lst <- map(eu_stage_text, ~gridtext::textbox_grob(
  text = .x,
  width = unit(0.95, "npc"),
  height = unit(2, "lines"),
  padding = unit(c(5, 5, 5, 5), "pt"), # top, right, bottom, left
  gp = gpar(fontsize = 14, fontface = "bold", col = "black"),
  box_gp = gpar(col = NA, fill = "grey95"),
  halign = 0.5, valign = 0.5
)
)

eu_titles <- cowplot::plot_grid(plotlist = eu_titles_grid_lst, ncol = 2, rel_widths = c(1, 1), align = "v", vjust = 0)

# using the fractions boxes defined for the ternary plot

eu_pt_106 <- cowplot::plot_grid(fracstg_eulerplots[[1]], fracstg_eulerplots[[4]], nrow = 1)
eu_pt_500 <- cowplot::plot_grid(fracstg_eulerplots[[2]], fracstg_eulerplots[[5]], nrow = 1)
eu_pt_ses <- cowplot::plot_grid(fracstg_eulerplots[[3]], fracstg_eulerplots[[6]], nrow = 1)

eu_p_lst <- list(eu_titles, fraction_titles_grid_lst[[1]],eu_pt_106, fraction_titles_grid_lst[[2]], eu_pt_500, fraction_titles_grid_lst[[3]], eu_pt_ses)
eu_p_h <- c(2, rep(c(1, 8), 3)) # 2+27+3 = 32

# creating the layout
euler_plot_final <- grid.arrange(grobs = eu_p_lst, ncol = 1, heights = eu_p_h)

ggsave(
  filename = file.path(project_root, "TARMS_euler_stage_fraction_circles_COUNTS_PCT_2LINE_1DP_REVIEW.png"),
  plot = euler_plot_final,
  dpi = 300,
  width = 14,
  height = 20,
  units = "cm",
  bg = "white"
)

## Euler summaries ####

euler_count_f <- function(x){

  turf   <- x$Turf
  rubble <- x$Rubble
  coral  <- x$Coral

  tibble(
    Turf_only = length(setdiff(turf, union(rubble, coral))),
    Rubble_only = length(setdiff(rubble, union(turf, coral))),
    Coral_only = length(setdiff(coral, union(turf, rubble))),
    Turf_Rubble = length(setdiff(intersect(turf, rubble), coral)),
    Turf_Coral = length(setdiff(intersect(turf, coral), rubble)),
    Rubble_Coral = length(setdiff(intersect(rubble, coral), turf)),
    Shared_all = length(Reduce(intersect, list(turf, rubble, coral))),
    Total = length(Reduce(union, list(turf, rubble, coral)))
  )
}

euler_summary <- map_dfr(fracstg_euler_dat, euler_count_f) %>%
  bind_cols(
    frac_hab_dat %>%
      select(fraction, stage) %>%
      mutate(
        stage_f = factor(stage, levels = stage_labels)
      ) %>%
      select(fraction, stage_f),
    .
  )

euler_summary %>% count(stage_f)
euler_summary

euler_summary_clean <- euler_summary %>%
  mutate(
    across(
      Turf_only:Shared_all,
      ~ paste0(.x, " (", round(.x / Total * 100, 1), "%)"),
      .names = "{.col}_n_pct"
    )
  ) %>%
  select(
    fraction, stage_f, Total,
    ends_with("_n_pct")
  )

euler_summary_clean

## pioneer-to-mature change table ####

euler_change <- euler_summary %>%
  select(-Total) %>%
  pivot_longer(
    cols = Turf_only:Shared_all,
    names_to = "region",
    values_to = "n_motus"
  ) %>%
  pivot_wider(
    names_from = stage_f,
    values_from = n_motus
  ) %>%
  mutate(
    Mature_minus_Pioneer = Mature - Pioneer
  ) %>%
  arrange(fraction, desc(abs(Mature_minus_Pioneer)))

euler_change

## pioneer-to-mature change table with counts and percentage-point change ####

euler_change_pct <- euler_summary %>%
  mutate(
    across(
      Turf_only:Shared_all,
      ~ .x / Total * 100,
      .names = "{.col}_pct"
    )
  ) %>%
  select(-Total) %>%
  pivot_longer(
    cols = -c(fraction, stage_f),
    names_to = "region",
    values_to = "value"
  ) %>%
  mutate(
    metric = if_else(str_detect(region, "_pct$"), "percent", "count"),
    region = str_remove(region, "_pct$")
  ) %>%
  pivot_wider(
    names_from = c(stage_f, metric),
    values_from = value
  ) %>%
  mutate(
    count_change = Mature_count - Pioneer_count,
    percent_point_change = Mature_percent - Pioneer_percent
  ) %>%
  mutate(
    across(contains("percent"), ~ round(.x, 1))
  ) %>%
  arrange(fraction, desc(abs(count_change)))

euler_change_pct

readr::write_excel_csv(
  euler_summary_clean %>%
    mutate(
      stage_f = recode(as.character(stage_f),
                       Mature = "Late")),
  file.path(project_root, "Figure6_euler_summary_clean.csv"))

readr::write_excel_csv(
  euler_change %>%
    dplyr::rename(
      Late = Mature,
      Late_minus_Pioneer = Mature_minus_Pioneer
    ),
  file.path(project_root, "Figure6_euler_pioneer_mature_change.csv")
)

readr::write_excel_csv(
  euler_change_pct %>%
    dplyr::rename(
      Late_count = Mature_count,
      Late_percent = Mature_percent
    ),
  file.path(project_root, "Figure6_euler_pioneer_mature_change_pct.csv")
)

# euler fit checks

euler_diagnostics <- tibble::tibble(
  fraction = frac_hab_dat$fraction,
  stage = frac_hab_dat$stage,
  stress = purrr::map_dbl(fracstg_euler_res, "stress"),
  diagError = purrr::map_dbl(fracstg_euler_res, "diagError")
)

print(euler_diagnostics, n = Inf)
print(euler_summary, n = Inf)

## LCBD ####

lcbd_gg_dat <- beta_fraction_res %>%
  mutate(
    s = map(pa_mat, vegan::specnumber)
  ) %>%
  select(fraction, meta, lcbd, s) %>%
  mutate(
    lcbd_val = map(lcbd, pluck("LCBD")),
    padj = map(lcbd, pluck("p.adj"))
  ) %>%
  select(-lcbd) %>%
  unnest(cols = c(meta, lcbd_val, padj, s))

lcbd_means <- lcbd_gg_dat %>%
  group_by(fraction) %>%
  summarise(
    mean = mean(lcbd_val),
    median = median(lcbd_val)
  )

lcbd_means_grp <- lcbd_gg_dat %>%
  group_by(fraction, stage_f, habitat_f) %>%
  summarise(
    mean = mean(lcbd_val),
    median = median(lcbd_val),
    ci_mean = misty::ci.mean(lcbd_val)$`result`
  ) %>%
  mutate(
    low = ci_mean$low,
    upp = ci_mean$upp
  )

lcbd_new_p <- lcbd_gg_dat %>%
  ggplot(ggplot2::aes(x = lcbd_val, y = habitat_f, shape = stage_f, group = stage_f)) +
  geom_vline(ggplot2::aes(xintercept = mean), colour = "indianred", linetype = 2, data = lcbd_means) +
  geom_linerange(ggplot2::aes(x = mean, xmin = low, xmax = upp), linewidth = 0.6, colour = "grey60", data = lcbd_means_grp, orientation = "y", position = position_dodge(width = 0.85)) +
  geom_point(ggplot2::aes(x = mean, colour = habitat_f), size = 5, position = position_dodge(width = 0.85), alpha = 0.7, data = lcbd_means_grp) +
  scale_colour_manual(values = set_names(hab_colors, hab_labels), name = "Habitat") +
  ggnewscale::new_scale_colour() +
  geom_jitter(aes(colour = padj < 0.05, group = stage_f), alpha = 0.5, position = position_jitterdodge(dodge.width = 0.75, seed = 123), show.legend = FALSE) + #
  scale_colour_manual(values = c("FALSE" = "grey50", "TRUE" = "red"), labels = c("Not significant", "Significant"), name = "Significance") +
  facet_wrap(
    ~fraction,
    ncol = 1,
    labeller = ggplot2::as_labeller(c(
      "106µm-500µm" = "106–500 µm",
      "500µm-2000µm" = "500–2000 µm",
      "Sessile" = "Sessile"
    ))
  ) +
  scale_shape_manual(
    values = stage_pch,
    breaks = c("Pioneer", "Mature"),
    labels = c("Pioneer", "Late"),
    name = "Stage"
  ) +
  scale_y_discrete(name = NULL, labels = hab_img) +
  guides(shape = guide_legend(order = 1), colour = guide_legend(order = 2)) +
  labs(y = NULL, x = "LCBD", caption = paste(
    "Red points: adjusted LCBD p < 0.05.",
    "Dashed line: fraction-wide mean LCBD."
  )) +
  theme_jr +
  theme(legend.position = "bottom", axis.text.y.left = ggtext::element_markdown(), plot.caption = ggtext::element_markdown(hjust = 0, colour = "grey50", size = 7), legend.box = "vertical", legend.spacing.y = unit(1, "mm"))

ggsave(filename = file.path(project_root, "TARMS_lcbd_final2.png"), lcbd_new_p, width = 10, height = 18, dpi = 300, units = "cm")

## LCBD summaries ####

lcbd_summary <- lcbd_gg_dat %>%
  group_by(fraction, stage_f, habitat_f) %>%
  summarise(
    n = n(),
    mean_lcbd = mean(lcbd_val, na.rm = TRUE),
    median_lcbd = median(lcbd_val, na.rm = TRUE),
    n_sig = sum(padj < 0.05, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    mean_lcbd = round(mean_lcbd, 5),
    median_lcbd = round(median_lcbd, 5)
  )

lcbd_summary

## Significant LCBD samples ####

lcbd_sig_samples <- lcbd_gg_dat %>%
  filter(padj < 0.05) %>%
  select(
    fraction,
    new_sample_code,
    stage_f,
    habitat_f,
    replicate,
    lcbd_val,
    padj,
    s
  ) %>%
  arrange(fraction, desc(lcbd_val)) %>%
  mutate(
    lcbd_val = round(lcbd_val, 5),
    padj = signif(padj, 3)
  )

lcbd_sig_samples

## LCBD tables

lcbd_fraction_names <- c(
  "106µm-500µm" = "106–500 µm",
  "500µm-2000µm" = "500–2000 µm",
  "Sessile" = "Sessile"
)

readr::write_excel_csv(
  lcbd_summary %>%
    mutate(
      fraction = dplyr::recode(fraction, !!!lcbd_fraction_names),
      stage_f = dplyr::recode(as.character(stage_f), Mature = "Late")
    ),
  file.path(project_root, "LCBD_summary_REVIEW.csv")
)

readr::write_excel_csv(
  lcbd_sig_samples %>%
    mutate(
      fraction = dplyr::recode(fraction, !!!lcbd_fraction_names),
      stage_f = dplyr::recode(as.character(stage_f), Mature = "Late")
    ),
  file.path(project_root, "LCBD_significant_samples_REVIEW.csv")
)

## ISA - lowest taxonomic rank ####

lowest_tax <- function(df, nas = c(NA, "Unclassified", "Undetermined"),
                       cols = c("Phylum", "Class", "Order", "Family", "Genus", "Species"),
                       nlab = FALSE, namecol = "lowtax_name") {
  ranks <- intersect(c("Kingdom", cols), names(df))
  dat <- df %>%
    mutate(across(all_of(ranks), ~ ifelse(.x %in% nas, NA, .x)))

  tx <- as.matrix(dat[, ranks, drop = FALSE])
  index <- max.col(!is.na(tx), ties.method = "last")
  rank <- ranks[index]
  name <- tx[cbind(seq_len(nrow(tx)), index)]
  rank[rowSums(!is.na(tx)) == 0] <- NA_character_

  dat$rank <- rank
  dat[[namecol]] <- if (nlab) {
    ifelse(is.na(name), NA_character_,
           paste0("(", tolower(substr(rank, 1, 1)), ") ", name))
  } else name
  as_tibble(dat)
}
## ISA ####
# reuse the rarefied matrices from Script 4
otu_info_isa <- multivar_dat %>%
  select(fraction, ps_clean, mat, meta) %>%
  mutate(
    taxt = map(ps_clean, ~data.frame(tax_table(.x)) %>% rownames_to_column("otu")),
    ftax = map(taxt, ~lowest_tax(.x, nas = c(NA, "Unclassified", "Undetermined", "no-match", ""), nlab = TRUE))
  )

# keep MOTUs present in at least two replicates of any stage-habitat group.
rep2g_f <- function(mat, grp){
  keep <- apply(mat, 2, function(x) {
    any(tapply(x, grp, sum) >= 2)
  })
  return(keep)
}

# function to calculate matrix
matrix_info_f <- function(x, grp){
  nsamp <- dim(x)[[1]]
  pa_mat <- decostand(x, "pa")
  res <- data.frame("otu" = dimnames(x)[[2]]) %>%
    mutate(
      occur = colSums(x > 0),
      prev = occur/nsamp,
      otu_rpsum = colSums(x),
      otu_rpmean = colMeans(x),
      rep2g = rep2g_f(pa_mat, grp)
    )
}

# prepare data for ISA
isa_dat <- otu_info_isa %>%
  mutate(
    pa_mat = map(mat, ~decostand(.x, "pa")),
    rp_mat = map(mat, ~decostand(.x, "total")),
    stghab = map(meta, ~interaction(.x$`stage_f`, .x$`habitat_f`, sep = "_", lex.order = TRUE)),
    info = map2(rp_mat, stghab, ~matrix_info_f(.x, .y)),
    combined = map2(ftax, info, ~ .x %>% left_join(.y, by = "otu") %>% mutate(famna = is.na(Family))),
    otu_filt = map(combined, ~ .x %>% filter(rep2g) %>% pull(otu)),
    mat_filt = map2(rp_mat, otu_filt, ~ .x[, .y, drop = FALSE])
  )

grp_levels <- levels(isa_dat$stghab[[3]])

all_comb <- multipatt(
  decostand(isa_dat$mat_filt[[1]], "pa"),
  isa_dat$stghab[[1]],
  func = "IndVal.g",
  control = permute::how(nperm = 1)
) %>% pluck("comb") %>% colnames()

restcomb <- c(
  1:6, # unique
  9, 14, 18, # habitat persistent
  22, 41, # stage persistent
  7, 45, 19, # habitat condition
  63 # core
)

# group this into a data.frame
isa_grps_ref <- tibble(comb = all_comb[restcomb], restcomb) %>% add_column(index = 1:nrow(.)) %>%
  mutate(
    grp_category = fct_collapse(
      as.character(index),
      "Unique" = 1:6, # Succession dynamics
      "Habitat filtering" = 7:9,
      "Stage filtering" = 10:11,
      "Habitat condition" = 12:14,
      "Core" = 15
    )
  )

isa_seed <- 1024
n_perm_isa <- 9999
set.seed(isa_seed)

tictoc::tic("ISA - 9999")
isa_res <- isa_dat %>%
  mutate(
    isa_pa = map2(
      mat_filt,
      stghab,
      ~ indicspecies::multipatt(
        vegan::decostand(.x, "pa"),
        cluster = .y,
        func = "IndVal.g",
        restcomb = restcomb,
        control = permute::how(nperm = n_perm_isa)
      )
    )
  )

tictoc::toc()

# checks

isa_res %>%
  dplyr::transmute(
    fraction,
    n_significant = purrr::map_int(
      isa_pa,
      ~ sum(
        p.adjust(.x$sign$p.value, method = "BH") < 0.05,
        na.rm = TRUE
      )
    )
  )

# function to filter the significant OTUs
isa_sigf_f <- function(df, taxinfo, alpha = 0.05, padjm = "BH"){
  res <- df %>%
    pluck("sign") %>%
    rownames_to_column("otu") %>%
    mutate(padj = p.adjust(p.value, padjm)) %>%
    filter(padj < alpha) %>%
    left_join(taxinfo, by = "otu") %>%
    left_join(isa_grps_ref, by = "index")
  return(res)
}

isa_plot_dat <- isa_dat %>%
  select(fraction, mat_filt, stghab, combined) %>%
  mutate(
    df = map(mat_filt, ~t(.x)),
    samp_lst = map2(df, stghab, ~ split(colnames(.x), .y)), # stghab is the factor or vector
    pool_mean = map2(df, samp_lst, ~ sapply(.y, function(i) rowMeans(.x[, i, drop = FALSE]))),
    pool_sum = map2(df, samp_lst, ~ sapply(.y, function(i) rowSums(.x[, i, drop = FALSE]))),
    grp_mean = map(pool_mean, ~ .x %>% data.frame %>% rownames_to_column("otu") %>% pivot_longer(cols = -otu, names_to = "grp", values_to = "mean_grp")),
    grp_sum = map(pool_sum, ~ .x %>% data.frame %>% rownames_to_column("otu") %>% pivot_longer(cols = -otu, names_to = "grp", values_to = "sum_grp")),
    all_isa = map2(isa_res$isa_pa, combined, ~ isa_sigf_f(.x, .y, alpha = 0.05))
  )

# plot the ISA
isagrp_col <- palette.colors(
  n = 8, palette = "Okabe-Ito", alpha = 1
)[2:6]

# format the species names
isa_plot_gg_dat <- isa_plot_dat %>% select(fraction, all_isa, grp_sum) %>%
  mutate(plotdata =  map2(
    isa_plot_dat$all_isa, isa_plot_dat$grp_sum, ~.x %>%
      mutate(
        lowtax_name = str_replace(lowtax_name, "^[(][s][)] (.*)$", "*\\1*"), # include genus?
        otu_namef = glue::glue('<span style = "font-size:6pt; color:slategray;">{otu}</span> {lowtax_name}')
      ) %>%
      left_join(.y) %>%
      mutate(
        habitat_f = factor(str_remove(grp, pattern = "^.*_"), levels = hab_labels, labels = hab_img),
        stage_f = factor(
          str_remove(grp, pattern = "_.*$"),
          levels = stage_labels,
          labels = c("Pioneer", "Late")
        ),
        grp = factor(grp, levels = grp_levels)
      )
  )
  )

unique(isa_plot_gg_dat$plotdata[[3]]$lowtax_name)

# get the phylum png files

# phylum images
phy_png <- as.character(fs::dir_ls(path = "img", regexp = "taxa.*png$"))
phy_lev <- str_extract(phy_png, "(?<=\\_)\\w+(?=\\.png)")
phy_lab <- purrr::map2_chr(
  phy_png, phy_lev,
  ~ as.character(glue::glue(
    "<img src='{.x}' width='13'/> <sup><span style='color:LightSlateGray;font-size:9pt;'>{.y}</span></sup>"
  ))
)

names(phy_lab) <- phy_lev

isa_plot_f <- function(x, rpsum_thr = 0.0025){
  p <- x %>%
    filter(famna == FALSE & sum_grp > 0 & otu_rpsum > rpsum_thr) %>%
    mutate(phylum_m = factor(Phylum, levels = phy_lev, labels = phy_lab)) %>%
    ggplot(aes(y = otu_namef, x = habitat_f, colour = grp_category)) + # colour = grp_category
    geom_point(aes(size = sum_grp)) +
    scale_size(range = c(0, 10), name = "Total relative abundance") +
    labs(x = NULL, y = NULL) +
    facet_grid(phylum_m ~ stage_f, space = "free", scales = "free", drop = TRUE) +
    scale_colour_manual(values = isagrp_col, name = NULL) +
    theme_jr + theme(legend.position = "right", axis.text.x = ggtext::element_markdown(), axis.text.y.left = ggtext::element_markdown(), strip.background.y = element_rect(fill = "grey99", colour = "grey99"), strip.text.y.right = ggtext::element_markdown(angle = 0, valign = 0.5), panel.spacing.y = unit(2, "pt"))
  return(p)
}

isa_plots_frac <- map(isa_plot_gg_dat$plotdata, isa_plot_f)

tax_ranks_col <- rev(c("#95f9c3","#7ed9b4","#67b9a4","#509995","#397885","#225876","#0b3866"))

# plot ISA taxa ranks

# function to plot the ranks
taxranks_plot_f <- function(isares, dat){ # isa_res$isa_pa and isa_dat$combined
  dat <- isares %>%
    pluck("sign") %>%
    rownames_to_column("otu") %>%
    left_join(dat, by = "otu") %>%
    mutate(
      padj = p.adjust(p.value, "BH"),
      isaotu = ifelse(padj < 0.05, TRUE, FALSE)
    ) %>%
    group_by(isaotu, famna, rank) %>%
    summarise(
      n = n()
    ) %>%
    ungroup() %>%
    mutate(
      category = case_when(
        isaotu == FALSE ~ "no",
        (isaotu == TRUE & famna == TRUE) ~ "low",
        (isaotu == TRUE & famna == FALSE) ~ "high"
      ),
      rankf = factor(rank, levels = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")),
      cat_fac = factor(category, levels = c("no", "low", "high"))
    )

  pl <- dat %>%
    ggplot(aes(x = "", y = n, fill = cat_fac)) +
    geom_bar(stat = "identity") +
    labs(x = NULL, y = "Number of MOTUs") +
    guides(fill = guide_legend(ncol = 1, theme = theme(legend.byrow = TRUE))) +
    scale_y_continuous(expand = expansion(mult = 0, add = c(0, 50))) +
    scale_fill_manual(values = c("gray95", "#ee9b00", "#509995"), labels = c("Not indicator", "Above Family", "Family or below"), name = NULL) + #labels = c("Not indicator", "Above Family", "Family, Genus or Species")
    theme_jr + theme(panel.border = element_blank(), legend.title.position = "top")

  pr <- dat %>%
    filter(isaotu == TRUE) %>%
    ggplot(aes(x = "", y = n)) +
    geom_bar(aes(fill = rankf), stat = "identity", width = 0.8) +
    labs(x = NULL, y = NULL) +
    guides(fill = guide_legend(ncol = 1, theme = theme(legend.byrow = TRUE))) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.10))) + #, add = c(0, 20))) +
    scale_fill_manual(values = tax_ranks_col, name = "Rank") +
    theme_jr + theme(panel.border = element_blank(), legend.position = "bottom", legend.title.position = "top")

  comb_plot <- cowplot::plot_grid(pl, pr, align = "hv", axis = "bt", rel_widths = c(4,6))
  comb_plot_final <- comb_plot + theme(plot.background = element_rect(colour = "grey70", linewidth = 2))

  return(comb_plot_final)
}

isa_tax_plots_frac <- map2(isa_res$isa_pa, isa_dat$combined, taxranks_plot_f)

isa_final_plot_f <- function(main, sec){
  leg <- cowplot::get_legend(main)
  mp <- main + theme(legend.position = "none")
  sidep <- cowplot::plot_grid(sec, leg, ncol = 1, rel_heights = c(7,3))
  finalp <- cowplot::plot_grid(mp, sidep, ncol = 2, rel_widths = c(6,4))
  return(finalp)
}

tst_isaplots <- map2(isa_plots_frac, isa_tax_plots_frac, isa_final_plot_f) %>% set_names(frac_lev)
iwalk(tst_isaplots, \(x, idx) ggplot2::ggsave(
  filename = file.path(project_root, paste0("ISA_plot_", idx, ".png")),
  plot = x, width = 24, height = 24, dpi = 300, units = "cm", bg = "white", scale = 1
))

save(isa_dat, isa_res, file = file.path(project_root, "TARMS_ISA_obj.RData"))

## ISA supplementary tables ####

isa_summary_susana <- imap_dfr(
  set_names(isa_res$isa_pa, frac_lev),
  function(x, frac_name) {
    x %>%
      pluck("sign") %>%
      rownames_to_column("otu") %>%
      mutate(
        padj = p.adjust(p.value, "BH"),
        significant = padj < 0.05
      ) %>%
      left_join(isa_dat$combined[[match(frac_name, frac_lev)]], by = "otu") %>%
      left_join(isa_grps_ref, by = "index") %>%
      filter(significant == TRUE) %>%
      mutate(
        fraction = frac_name,
        tax_resolution = ifelse(famna == TRUE, "Above family", "Family or below")
      )
  }
)

isa_summary_susana_counts <- isa_summary_susana %>%
  group_by(fraction) %>%
  summarise(
    n_significant_indicator_MOTUs = n(),
    n_family_or_below = sum(tax_resolution == "Family or below", na.rm = TRUE),
    n_above_family = sum(tax_resolution == "Above family", na.rm = TRUE),
    n_stage_filtering = sum(grp_category == "Stage filtering", na.rm = TRUE),
    n_habitat_filtering = sum(grp_category == "Habitat filtering", na.rm = TRUE),
    n_unique = sum(grp_category == "Unique", na.rm = TRUE),
    n_habitat_condition = sum(grp_category == "Habitat condition", na.rm = TRUE),
    n_core = sum(grp_category == "Core", na.rm = TRUE),
    .groups = "drop"
  )

isa_summary_susana_counts

isa_fraction_labels <- c(
  "106um" = "106–500 µm",
  "500um" = "500–2000 µm",
  "SES" = "Sessile"
)

readr::write_excel_csv(
  isa_summary_susana_counts %>%
    dplyr::mutate(
      fraction = dplyr::recode(fraction, !!!isa_fraction_labels)
    ),
  file.path(project_root, "Supplementary_Table_ISA_summary_counts.csv")
)

isa_detail_susana <- isa_summary_susana %>%
  transmute(
    fraction,
    MOTU = otu,
    indicator_category = grp_category,
    indicator_group = stringr::str_replace_all(
      comb, "Mature_", "Late_"
    ),
    tax_resolution,
    rank,
    lowtax_name,
    Phylum,
    Class,
    Order,
    Family,
    Genus,
    Species,
    statistic = stat,
    p_value = p.value,
    p_adjusted_BH = padj
  ) %>%
  arrange(
    fraction,
    indicator_category,
    Phylum,
    rank,
    lowtax_name
  )

readr::write_excel_csv(
  isa_detail_susana %>%
    dplyr::mutate(
      fraction = dplyr::recode(
        fraction, !!!isa_fraction_labels
      )
    ),
  file.path(project_root, "Supplementary_Table_ISA_significant_MOTUs.csv"),
  na = ""
)

## Figure 7 - panel exports ####

spec <- list(
  "106um" = list(letter = "A", title = "106-500 µm fraction", h = 35),
  "500um" = list(letter = "B", title = "500-2000 µm fraction", h = 25),
  "SES"   = list(letter = "C", title = "Sessile fraction", h = 48)
)

fig_dir <- file.path(plots_dir, "PAPER", "Figure7_R1-17_REVIEW_ONLY")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

panels <- imap(spec, function(s, f) {

  header <- cowplot::ggdraw() +
    cowplot::draw_label(
      paste0(s$letter, ") ", s$title),
      x = 0.02, y = 0.5,
      hjust = 0, vjust = 0.5,
      fontface = "bold", size = 13
    )

  panel <- cowplot::plot_grid(
    header,
    tst_isaplots[[f]],
    ncol = 1,
    rel_heights = c(1.4, s$h - 1.4)
  )

  name <- paste0("Figure_7", s$letter)

  ggplot2::ggsave(
    file.path(fig_dir, paste0(name, ".png")),
    panel,
    width = 28, height = s$h,
    units = "cm", dpi = 300, bg = "white"
  )

  ggplot2::ggsave(
    file.path(fig_dir, paste0(name, ".pdf")),
    panel,
    width = 28, height = s$h,
    units = "cm", bg = "white"
  )

  # Convert the PNG rather than rerendering the plot as TIFF
  if (requireNamespace("magick", quietly = TRUE)) {
    magick::image_write(
      magick::image_read(file.path(fig_dir, paste0(name, ".png"))),
      path = file.path(fig_dir, paste0(name, ".tiff")),
      format = "tiff",
      compression = "lzw"
    )
  }
  panel
})

# Combined version - no duplicate A/B/C labels
combined <- cowplot::plot_grid(
  plotlist = panels,
  ncol = 1,
  rel_heights = c(35, 25, 48)
)

ggplot2::ggsave(
  file.path(fig_dir, "Figure_7_ABC_COMBINED.pdf"),
  combined,
  width = 28, height = 108,
  units = "cm", bg = "white", limitsize = FALSE
)

## Habitat-related indicators ####

isa_hab_related <- isa_summary_susana %>%
  filter(grp_category %in% c("Habitat filtering", "Habitat condition")) %>%
  arrange(fraction, grp_category, comb, Phylum, lowtax_name)

isa_hab_related_compact <- isa_hab_related %>%
  transmute(
    fraction,
    MOTU = otu,
    indicator_category = grp_category,
    indicator_group = stringr::str_replace_all(
      comb, "Mature_", "Late_"
    ),
    comb,
    lowtax_name,
    Phylum,
    Order,
    Family,
    Genus,
    Species,
    statistic = stat,
    p_adjusted_BH = padj
  ) %>%
  arrange(fraction, indicator_category, comb, lowtax_name)

print(as.data.frame(isa_hab_related_compact), row.names = FALSE, na.print = "")

isa_hab_related_df <- as.data.frame(isa_hab_related)

readr::write_excel_csv(
  isa_hab_related_df,
  file.path(project_root, "ISA_habitat_related_indicator_audit.csv"),
  na = ""
)

readr::write_excel_csv(
  isa_hab_related_compact,
  file.path(project_root, "ISA_habitat_related_indicator_audit_COMPACT.csv"),
  na = ""
)

capture.output(sessionInfo(), file = file.path(output_dir, "script5_sessionInfo.txt"))
save_env("ECOLOGY_SUCCESSION_PAPER_ENVIRONMENT")
