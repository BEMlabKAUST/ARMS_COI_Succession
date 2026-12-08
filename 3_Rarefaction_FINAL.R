
source("00_setup_paths_packages_FINAL.R")


## data ####

ps_arms_phyloseq <- readRDS(file.path(output_dir, "ps_arms_final_noTCLD.rds"))

ps_arms_phyloseq

meta_ps <- data.frame(sample_data(ps_arms_phyloseq))
fractions <- levels(meta_ps$frac)

fraction_titles <- c(
  "106um" = "106–500 µm",
  "500um" = "500–2000 µm",
  "SES" = "Sessile"
)

stopifnot(identical(fractions, c("106um", "500um", "SES")))


## phyloseq by fraction ####

ps_frac_list <- set_names(
  map(fractions, function(f) {
    keep_ids <- rownames(meta_ps)[meta_ps$frac == f]
    ps <- prune_samples(keep_ids, ps_arms_phyloseq)
    prune_taxa(taxa_sums(ps) > 0, ps)
  }),
  fractions
)

map(ps_frac_list, sample_sums)


## sessile depth outlier ####

outlier_id <- "mature_run1__SESH4A3_SESH4A3_N720-N506_L001"

stopifnot(outlier_id %in% sample_names(ps_frac_list$SES))

sample_sums(ps_frac_list$SES)[outlier_id]
summary(sample_sums(ps_frac_list$SES))

# Exclude the low-depth sessile sample used in the manuscript
ps_frac_list$SES <- prune_samples(
  base::setdiff(sample_names(ps_frac_list$SES), outlier_id),
  ps_frac_list$SES
)

ps_frac_list$SES <- prune_taxa(
  taxa_sums(ps_frac_list$SES) > 0,
  ps_frac_list$SES
)

map_int(ps_frac_list, nsamples)
map_int(ps_frac_list, ntaxa)


## rarefaction data ####

frac_dat <- tibble(
  fraction = fractions,
  ps = ps_frac_list
) %>%
  mutate(
    mat = map(ps, ~ {
      m <- as(otu_table(.x), "matrix")
      if (taxa_are_rows(.x)) t(m) else m
    }),
    meta = map(ps, ~ data.frame(sample_data(.x))),
    rare_depth = map_dbl(ps, ~ min(sample_sums(.x)))
  )

stopifnot(
  identical(unname(map_int(frac_dat$ps, nsamples)), c(24L, 24L, 22L)),
  all(map2_lgl(frac_dat$mat, frac_dat$meta,
               ~ identical(rownames(.x), rownames(.y)))),
  all(frac_dat$rare_depth > 0)
)

frac_dat

frac_dat %>% select(fraction, rare_depth)


## rarefaction curves ####

rarefaction_step <- 500

frac_dat <- frac_dat %>%
  mutate(
    rarecurve = map(mat, ~ vegan::rarecurve(
      .x,
      step = rarefaction_step,
      tidy = TRUE
    )),
    rarecurve = map(rarecurve, ~ .x %>%
      transmute(
        Reads = Sample,
        MOTUs = Species,
        Sample = as.character(Site)
      ))
  )

frac_dat$rarecurve[[1]]

rarecurve_plot_f <- function(df_rare, md, f, rare_depth) {

  df_rare_end <- df_rare %>%
    group_by(Sample) %>%
    slice_tail(n = 1) %>%
    ungroup() %>%
    left_join(rownames_to_column(md, "Sample"), by = "Sample") %>%
    mutate(
      label = paste0(
        ifelse(stage == "mature", "Late", "Pioneer"),
        "_", habitat, replicate
      )
    )

  ggplot(df_rare, aes(x = Reads, y = MOTUs, group = Sample)) +
    geom_line(color = "steelblue") +
    geom_vline(
      xintercept = rare_depth,
      linetype = "dashed",
      color = "red",
      linewidth = 0.7
    ) +
    ggrepel::geom_text_repel(
      data = df_rare_end,
      aes(label = label),
      nudge_x = 0.02 * max(df_rare$Reads),
      size = 2.1,
      color = "red",
      min.segment.length = 0,
      max.overlaps = Inf
    ) +
    labs(
      title = paste0("Rarefaction curves (", fraction_titles[f], ")"),
      subtitle = paste0(
        "Rarefaction depth: ",
        format(rare_depth, big.mark = ",", scientific = FALSE),
        " reads"
      ),
      x = "Number of reads",
      y = "Number of MOTUs"
    ) +
    ggtern::theme_minimal(base_size = 12)
}

frac_dat <- frac_dat %>%
  mutate(
    p_rc = pmap(
      list(rarecurve, meta, fraction, rare_depth),
      rarecurve_plot_f
    )
  )

frac_dat$p_rc[[1]]
frac_dat$p_rc[[2]]
frac_dat$p_rc[[3]]

walk2(frac_dat$p_rc, frac_dat$fraction, ~ ggsave(
  file.path(plots_dir, "FracDiversity", paste0("rarecurve_withLine_", .y, ".png")),
  .x, width = 8, height = 5, dpi = 300
))

# all fractions in one figure (Supplementary Figure S2)
rc_fractions <- cowplot::plot_grid(plotlist = frac_dat$p_rc, ncol = 1, align = "v", labels = c("A", "B", "C"))

ggsave(file.path(plots_dir, "FracDiversity", "rarecurve_withLine_all_fractions.png"),
       rc_fractions, width = 8, height = 15, dpi = 300)


## rarefaction ####

rf_seed <- 123

ps_rf_list <- map2(
  frac_dat$ps,
  frac_dat$rare_depth,
  function(ps, depth) {
    set.seed(rf_seed)
    phyloseq::rarefy_even_depth(
      ps,
      sample.size = depth,
      rngseed = rf_seed,
      replace = FALSE,
      trimOTUs = TRUE
    )
  }
) %>%
  set_names(fractions)

map(ps_rf_list, sample_sums)
map_int(ps_rf_list, nsamples)
map_int(ps_rf_list, ntaxa)

stopifnot(
  all(map2_lgl(ps_rf_list, frac_dat$rare_depth,
               ~ all(sample_sums(.x) == .y)))
)


## export ####

iwalk(ps_rf_list, ~ saveRDS(
  .x,
  file.path(output_dir, paste0("ps_rarefied_", .y, ".rds"))
))

saveRDS(ps_rf_list, file.path(output_dir, "ps_rarefied_by_fraction.rds"))

save_env("SCRIPT_3_ENVIRONMENT(ECOLOGY_SUCCESSION_PAPER)")
