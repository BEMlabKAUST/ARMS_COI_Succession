
library(tidyverse)
library(vegan)
library(patchwork)
library(conflicted)

conflicts_prefer(
  dplyr::filter,
  dplyr::select,
  dplyr::recode
)


## paths ####

base_dir <- file.path("data", "benthic_composition")
out_dir <- file.path("output", "benthic_composition")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

replicate_files <- c(
  file.path(base_dir, "H1 (TAD)", paste0("H1R", 1:3, ".csv")),
  file.path(base_dir, "H3 (CRD)", paste0("H3R", 1:3, ".csv")),
  file.path(base_dir, "H4 (CTHD)", paste0("H4R", 1:3, ".csv"))
)

stopifnot(all(file.exists(replicate_files)))


## categories ####

hab_map <- c(
  "H1 (TAD)" = "TURF",
  "H3 (CRD)" = "RUBBLE",
  "H4 (CTHD)" = "CORAL"
)

drop_cats <- c("ARMS", "TAPE OR WAND OR SHADOW", "TWS", "CORAL MORPHOLOGY")

merge_to_other <- c("HYDROZOA", "MUSSELS", "MACROALGAE")

display_map <- c(
  "SAND" = "Sand",
  "ROCK" = "Rock",
  "CORAL RUBBLE" = "Coral Rubble",
  "TURF ALGAE ON ROCK" = "Turf Algae on Rock",
  "TURF ALGAE ON RUBBLE" = "Turf Algae on Rubble",
  "TURF ALGAE" = "Turf Algae",
  "CCA" = "CCA",
  "SPONGE" = "Sponge",
  "SOFT CORALS" = "Soft Corals",
  "HARD CORAL" = "Hard Coral",
  "OTHER TAXA" = "Other Taxa"
)

lvl <- c(
  "Sand", "Rock", "Coral Rubble",
  "Turf Algae on Rubble", "Turf Algae on Rock", "Turf Algae",
  "CCA", "Sponge", "Soft Corals", "Hard Coral", "Other Taxa"
)


## CPCe data ####

clean_category_f <- function(x) {
  x %>%
    str_to_upper() %>%
    str_squish() %>%
    str_remove("\\s*\\([^\\)]*\\)\\s*$") %>%
    str_trim() %>%
    str_replace_all("CRUSTOSE CORALLINE ALGAE", "CCA") %>%
    str_replace_all("^CORAL$", "HARD CORAL")
}

parse_cpce_f <- function(file) {
  raw <- suppressWarnings(
    read_csv(file, col_names = FALSE, show_col_types = FALSE)
  )

  start <- which(str_detect(coalesce(raw$X1, ""), fixed("RESULTS SUMMARY CHART")))[1]
  end <- which(str_detect(coalesce(raw$X1, ""), regex("^TOTALS$", ignore_case = TRUE)))
  end <- end[end > start][1]

  stopifnot(!is.na(start), !is.na(end), end > start + 1)

  raw %>%
    slice((start + 1):(end - 1)) %>%
    transmute(
      cpce_label_raw = str_trim(as.character(X1)),
      Points = parse_number(as.character(X2)),
      Percent = parse_number(str_replace_all(as.character(X3), ",", "."))
    ) %>%
    filter(
      !is.na(cpce_label_raw),
      cpce_label_raw != "",
      str_to_upper(cpce_label_raw) != "CATEGORIES"
    ) %>%
    mutate(
      cpce_code = str_match(cpce_label_raw, "\\(([^\\)]*)\\)\\s*$")[, 2],
      category_clean = clean_category_f(cpce_label_raw),
      Habitat_old = basename(dirname(file)),
      Replicate = str_match(basename(file), "(R[1-3])")[, 2]
    ) %>%
    filter(!is.na(category_clean), category_clean != "")
}

cpce_data <- map_dfr(replicate_files, parse_cpce_f)

all_long <- cpce_data %>%
  filter(!is.na(Points), !is.na(Percent)) %>%
  mutate(
    Habitat = factor(
      dplyr::recode(Habitat_old, !!!hab_map),
      levels = c("TURF", "RUBBLE", "CORAL")
    ),
    Category = category_clean
  )

all_long %>%
  group_by(Habitat, Replicate) %>%
  summarise(total = sum(Percent), .groups = "drop")


## benthic composition ####

all_long2 <- all_long %>%
  filter(!Category %in% drop_cats) %>%
  mutate(
    Category = if_else(Category %in% merge_to_other, "OTHER TAXA", Category),
    Category = dplyr::recode(Category, !!!display_map)
  )

stopifnot(all(all_long2$Category %in% lvl))

# Renormalize after excluding survey artefacts
all_long3 <- all_long2 %>%
  group_by(Habitat, Replicate) %>%
  mutate(Percent_renorm = Percent / sum(Percent) * 100) %>%
  ungroup()

rep_long <- all_long3 %>%
  group_by(Habitat, Replicate, Category) %>%
  summarise(Percent = sum(Percent_renorm), .groups = "drop") %>%
  mutate(sample_id = paste(Habitat, Replicate, sep = "_"))

rep_wide <- rep_long %>%
  select(sample_id, Habitat, Replicate, Category, Percent) %>%
  pivot_wider(names_from = Category, values_from = Percent, values_fill = 0)

summary_tbl <- rep_long %>%
  group_by(Habitat, Category) %>%
  summarise(
    mean_percent = mean(Percent),
    sd_percent = sd(Percent),
    .groups = "drop"
  )

summary_tbl

summary_tbl %>%
  group_by(Habitat) %>%
  summarise(total = sum(mean_percent))


## composition matrix ####

mat <- rep_wide %>%
  select(-Habitat, -Replicate) %>%
  column_to_rownames("sample_id") %>%
  as.data.frame()

meta_df <- rep_wide %>%
  select(sample_id, Habitat, Replicate) %>%
  as.data.frame()

rownames(meta_df) <- meta_df$sample_id

stopifnot(
  nrow(mat) == 9,
  all(table(meta_df$Habitat) == 3),
  identical(rownames(mat), rownames(meta_df)),
  all(abs(rowSums(mat) - 100) < 1e-8)
)

mat
mat_sqrt <- sqrt(mat)


## PERMANOVA and PERMDISP ####

set.seed(1)
adon <- adonis2(
  mat_sqrt ~ Habitat,
  data = meta_df,
  method = "bray",
  permutations = 999
)

bc <- vegdist(mat_sqrt, method = "bray")
bd <- betadisper(bc, group = meta_df$Habitat, type = "centroid")
bd_perm <- permutest(bd, permutations = 999)

adon
bd_perm


## nMDS ####

set.seed(2)
nmds <- metaMDS(
  mat_sqrt,
  distance = "bray",
  k = 2,
  trymax = 200,
  autotransform = FALSE,
  trace = 0
)

nmds

scores_df <- as.data.frame(vegan::scores(nmds, display = "sites")) %>%
  rownames_to_column("sample_id") %>%
  left_join(meta_df %>% select(sample_id, Habitat), by = "sample_id")


## benthic composition plot ####

pal <- c(
  "Sand" = "#E7DFC2",
  "Rock" = "#5F5F5F",
  "Coral Rubble" = "#D9C29C",
  "Turf Algae on Rubble" = "#CDBB8B",
  "Turf Algae on Rock" = "#9FC8A7",
  "Turf Algae" = "#66B2A3",
  "CCA" = "#E6B3C2",
  "Sponge" = "#8FA8E0",
  "Soft Corals" = "#C8B79A",
  "Hard Coral" = "#D98C8C",
  "Other Taxa" = "#E89C3D"
)

hab_pal <- c(
  "TURF" = "#8BC97C",
  "RUBBLE" = "#E8B04F",
  "CORAL" = "#D37E87"
)

plot_df <- summary_tbl %>%
  group_by(Category) %>%
  filter(sum(mean_percent) > 0) %>%
  ungroup() %>%
  mutate(Category = factor(Category, levels = lvl))

p <- ggplot(plot_df, aes(x = Habitat, y = mean_percent, fill = Category)) +
  geom_col(width = 0.7, color = "white", linewidth = 0.25) +
  scale_y_continuous(expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 100)) +
  scale_fill_manual(values = pal, drop = TRUE) +
  labs(
    x = NULL,
    y = "Percentage cover",
    fill = NULL,
    title = "Benthic composition"
  ) +
  ggtern::theme_classic(base_size = 13) +
  theme(
    legend.position = "right",
    legend.key.height = grid::unit(0.6, "lines"),
    axis.text.x = element_text(face = "bold"),
    plot.title = element_text(face = "bold", hjust = 0)
  )

p

ggsave(
  file.path(out_dir, "benthic_composition_TURF_RUBBLE_CORAL_UPDATED.png"),
  p, width = 10, height = 7.5, dpi = 300
)

ggsave(
  file.path(out_dir, "benthic_composition_TURF_RUBBLE_CORAL_UPDATED.pdf"),
  p, width = 10, height = 7.5
)


## supplementary figure S1 ####

pA <- p +
  labs(subtitle = "A") +
  theme(plot.subtitle = element_text(face = "bold", size = 14, hjust = 0))

pB <- ggplot(scores_df, aes(x = NMDS1, y = NMDS2, color = Habitat, shape = Habitat)) +
  geom_point(size = 3.8, alpha = 0.95) +
  ggplot2::theme_classic(base_size = 13) +
  labs(
    subtitle = "B",
    x = "nMDS1",
    y = "nMDS2",
    color = "Habitat",
    shape = "Habitat"
  ) +
  scale_color_manual(values = hab_pal) +
  theme(
    plot.subtitle = element_text(face = "bold", size = 14, hjust = 0),
    legend.position = "right"
  )

fig1 <- pA + pB + plot_layout(widths = c(1.35, 1))

fig1

ggsave(
  file.path(out_dir, "Supplementary_Figure_1_BenthicComposition_Compositional.png"),
  fig1, width = 14, height = 7.5, dpi = 600, bg = "white"
)

ggsave(
  file.path(out_dir, "Supplementary_Figure_1_BenthicComposition_Compositional.pdf"),
  fig1, width = 14, height = 7.5, bg = "white"
)


## supplementary table S1 ####

cpce_category_coding_tbl <- cpce_data %>%
  distinct(cpce_label_raw, cpce_code, category_clean) %>%
  mutate(
    final_category = case_when(
      category_clean %in% drop_cats ~ "Not included",
      category_clean %in% merge_to_other ~ "Other Taxa",
      TRUE ~ dplyr::recode(category_clean, !!!display_map)
    ),
    action = case_when(
      category_clean %in% drop_cats ~ "Excluded before renormalization",
      category_clean %in% merge_to_other ~ "Merged into Other Taxa",
      TRUE ~ "Retained"
    ),
    remarks = case_when(
      category_clean == "ARMS" ~
        "Artificial sampling unit; excluded from benthic-cover composition.",
      category_clean == "TAPE OR WAND OR SHADOW" ~
        "Survey artefact/shadow category; excluded before renormalization.",
      category_clean == "CORAL MORPHOLOGY" ~
        "Annotation descriptor rather than benthic-cover category; excluded before renormalization.",
      category_clean %in% c("TURF ALGAE ON ROCK", "TURF ALGAE ON RUBBLE") ~
        "Turf algae retained separately by underlying substrate.",
      category_clean %in% merge_to_other ~
        "Minor biological category merged into Other Taxa for plotting and analysis.",
      category_clean == "OTHER TAXA" ~
        "Retained as pooled minor-taxa category.",
      TRUE ~ "Retained as benthic-cover category."
    ),
    action_order = match(
      action,
      c("Excluded before renormalization", "Merged into Other Taxa", "Retained")
    )
  ) %>%
  arrange(action_order, final_category, category_clean) %>%
  transmute(
    `Raw CPCe label` = cpce_label_raw,
    `CPCe code` = cpce_code,
    `Cleaned category` = category_clean,
    `Final analytical category` = final_category,
    `Treatment` = action,
    `Remarks` = remarks
  )

cpce_category_coding_tbl


## supplementary table S2 ####

bd_tab <- as.data.frame(bd_perm$tab)

benthic_stats_tbl <- tibble(
  table = "Supplementary Table Benthic Composition PERMANOVA/PERMDISP",
  analysis = c("PERMANOVA", "PERMDISP"),
  purpose = c(
    "Test whether benthic composition differs among habitats",
    "Test whether multivariate dispersion differs among habitats"
  ),
  response = c(
    "Square-root transformed replicate-level percent cover composition",
    "Bray-Curtis distances from square-root transformed replicate-level percent cover composition"
  ),
  distance = "Bray-Curtis",
  grouping = "Habitat",
  permutations = 999,
  n_total_replicates = nrow(meta_df),
  n_replicates_per_habitat = "3 per habitat",
  Df_model = c(adon$Df[1], bd_tab$Df[1]),
  Df_residual = c(adon$Df[2], bd_tab$Df[2]),
  SumOfSqs_model = c(adon$SumOfSqs[1], bd_tab[1, "Sum Sq"]),
  SumOfSqs_residual = c(adon$SumOfSqs[2], bd_tab[2, "Sum Sq"]),
  MeanSqs_model = c(NA_real_, bd_tab[1, "Mean Sq"]),
  MeanSqs_residual = c(NA_real_, bd_tab[2, "Mean Sq"]),
  R2 = c(adon$R2[1], NA_real_),
  F = c(adon$F[1], bd_tab$F[1]),
  p_value = c(adon$`Pr(>F)`[1], bd_tab[1, "Pr(>F)"])
) %>%
  mutate(across(where(is.numeric), ~ round(.x, 5)))

benthic_stats_tbl


## export ####

write_excel_csv(
  summary_tbl,
  file.path(out_dir, "Supplementary_Data_BenthicComposition_TURF_RUBBLE_CORAL.csv")
)

write_csv(
  rep_long,
  file.path(out_dir, "Supplementary_Data_BenthicComposition_REPLICATElevel_long.csv")
)

write_csv(
  rep_wide,
  file.path(out_dir, "Supplementary_Data_BenthicComposition_REPLICATElevel_wide.csv")
)

write_csv(
  cpce_category_coding_tbl,
  file.path(out_dir, "Supplementary_Table_S1_CPCe_category_coding.csv")
)

write_csv(
  benthic_stats_tbl,
  file.path(out_dir, "Supplementary_Table_BenthicComposition_PERMANOVA_PERMDISP.csv")
)
