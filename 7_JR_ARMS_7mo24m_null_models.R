## C1P1 - Raup-Crick null models and centroid distances ####

library(vegan)
library(permute)

seed <- 123
n_sim_null <- 9999
n_perm <- 9999

## community matrices ####

hab_pairs <- combn(hab_lev, 2, simplify = FALSE)
multivar_temporal <- expand_grid(habitat = hab_lev, fraction = frac_labels) %>%
  mutate(ps = map2(habitat, fraction, function(h, f){
    ps <- multivar_dat$ps[[match(f, multivar_dat$fraction)]]
    prune_samples(sample_data(ps)$habitat == h, ps)
  })) %>%
  mutate(
    ps_clean = map(ps, ~prune_taxa(taxa_sums(.x) > 0, .x)),
    mat = map(ps_clean, ~otu_table(.x) %>% t() %>% as.data.frame()),
    meta = map(ps_clean, ~sample_data(.x) %>% as_tibble() %>%
      mutate(
        stage_f = factor(stage, levels = stage_lev, labels = stage_labels),
        habitat_f = factor(habitat, levels = hab_lev, labels = hab_labels)
      )),
    tax = map(ps_clean, ~tax_table(.x) %>% as_tibble())
  )

# 3 broad, 6 spatial and 9 temporal matrices
arms_df <- bind_rows(
  multivar_dat      %>% mutate(analysis = "broad"),
  frac_hab_dat      %>% mutate(analysis = "spatial"),
  multivar_temporal %>% mutate(analysis = "temporal")
) %>%
  select(analysis, fraction, stage, habitat, everything())

arms_df
stopifnot(all(map2_lgl(arms_df$mat, arms_df$meta,
                       ~ identical(rownames(.x), .y$new_sample_code))))

## functions ####

## subset a dist WITHOUT recomputing it (keeps the original species pool)
## recomputing raupcrick on the subset = a different, subset-specific pool
dist_subset <- function(d, idx) as.dist(as.matrix(d)[idx, idx])

## one row per pair, in the same order as as.vector(dist)
pair_frame <- function(meta) {
  ij <- t(combn(nrow(meta), 2))
  data.frame(i = ij[, 1], j = ij[, 2])
}

## Monte Carlo test

mc_test <- function(d, meta, stat, control, max_enum = 50000, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n  <- nrow(meta); dv <- as.vector(d); pf <- pair_frame(meta)
  np <- numPerms(n, control)
  if (np <= max_enum) {
    setComplete(control) <- TRUE; setMaxperm(control) <- max_enum
    P <- allPerms(n, control = control)            # excludes the observed order
  } else {
    P <- shuffleSet(n, control = control)
  }
  obs  <- stat(dv, meta, pf)
  null <- apply(P, 1, function(p) stat(dv, meta[p, , drop = FALSE], pf))
  structure(list(statistic = obs, null = null, nperm = nrow(P), exact = np <= max_enum,
                 p = (sum(null >= obs - sqrt(.Machine$double.eps)) + 1) / (nrow(P) + 1),
                 ses = (obs - mean(null)) / sd(null)),
            class = "mc_test")
}

print.mc_test <- function(x, ...)
  cat(sprintf("stat = %.4f  SES = %.2f  p = %.4f  (%d %s permutations)\n",
              x$statistic, x$ses, x$p, x$nperm, if (x$exact) "complete" else "random"))

## statistics: difference in mean dissimilarity, restricted to chosen pair sets
## TIME, only within-habitat pairs: different-time minus same-time
stat_stage_within <- function(dv, m, pf) {
  sh <- m$habitat[pf$i] == m$habitat[pf$j]; st <- m$stage[pf$i] == m$stage[pf$j]
  mean(dv[sh & !st]) - mean(dv[sh & st])
}
## HABITAT, only same-time pairs: between-habitat minus within-habitat
stat_habitat <- function(dv, m, pf) {
  sh <- m$habitat[pf$i] == m$habitat[pf$j]; st <- m$stage[pf$i] == m$stage[pf$j]
  mean(dv[st & !sh]) - mean(dv[st & sh])
}
## INTERACTION proxy: heterogeneity among habitats in within-habitat time shift
stat_stage_by_habitat <- function(dv, m, pf) {
  sh <- m$habitat[pf$i] == m$habitat[pf$j]; st <- m$stage[pf$i] == m$stage[pf$j]
  h  <- m$habitat[pf$i]
  shift <- tapply(seq_along(dv), h, function(k) {
    k <- k[sh[k]]; mean(dv[k][!st[k]]) - mean(dv[k][st[k]])
  })
  var(shift, na.rm = TRUE)
}

mc_table <- function(lst) data.frame(
  test = names(lst), statistic = sapply(lst, `[[`, "statistic"),
  SES = sapply(lst, `[[`, "ses"), p = sapply(lst, `[[`, "p"),
  nperm = sapply(lst, `[[`, "nperm"), exact = sapply(lst, `[[`, "exact"),
  row.names = NULL)

rc_seeded <- function(x, seed = 123, null = "r1", nsimul = 9999){
  set.seed(seed)
  rc <- raupcrick(x, null = null, nsimul = nsimul, chase = FALSE)
  return(rc)
}

mrpp_seeded <- function(d, g, seed = 123, permutations = 9999){
  set.seed(seed)
  mrpp <- mrpp(dat = d, grouping  = g, permutations = permutations, weight.type = 3)
  return(mrpp)
}

hab_pw_mc <- function(d, meta, hab_pairs, seed) {
  map(hab_pairs, function(pr) {
    idx <- which(meta$habitat %in% pr)
    md  <- droplevels(meta[idx, ])
    mc_test(
      dist_subset(d, idx), md, stat_habitat,
      how(blocks = md$stage, within = Within(type = "free"), nperm = n_perm),
      seed = seed
    )
  }) |> set_names(map_chr(hab_pairs, paste, collapse = "_vs_"))
}

## spatial ####
tictoc::tic()
null_spatial <- arms_df |>
  filter(analysis == "spatial") |>
  select(-tax, -starts_with("ps")) |>
  mutate(
    rc = map(mat, ~rc_seeded(.x, seed = seed, null = "r1", nsimul = n_sim_null))
  )
tictoc::toc()

null_spatial_mat <- null_spatial |>
  select(-mat) |>
  mutate(
    pscheme = map(meta, ~ how(blocks = .x$`stage_f`, within = Within(type = "free"), nperm = n_perm)),
    md = map2(rc, meta, ~ meandist(.x, .y$`habitat_f`)),
    betadisper = map2(rc, meta, ~betadisper(d = .x, group = .y$`habitat`, sqrt.dist = TRUE, add = "lingoes")),
    mrpp = pmap(list(rc, meta, pscheme), ~ mrpp_seeded(..1, ..2$`habitat_f`, permutations = ..3, seed = seed)),
    cs = map(md, ~summary(.x) |> pluck("CS")),
    mc = pmap(list(rc, meta, pscheme), ~ mc_test(..1, ..2, stat_habitat, control = ..3, seed = seed)),
    mc_pw = map2(rc, meta, ~hab_pw_mc(d = .x, meta = .y, hab_pairs = hab_pairs, seed = seed))
  )

# first spatial comparison
null_spatial$mat[[1]]
null_spatial_mat$md[[1]]
null_spatial_mat$mrpp[[1]]
null_spatial_mat$mc[[1]]

# Holm correction across habitat pairs
spatial_pairwise <- map(null_spatial_mat$mc_pw,
                        ~ mc_table(.x) %>% mutate(p_holm = p.adjust(p, "holm")))
spatial_pairwise

# spatial summary
summary_spatial <- null_spatial_mat |>
  mutate(mds = map(md, summary)) |>
  transmute(analysis, fraction, stage, habitat,
            W = map_dbl(mds, ~pluck(.x, "W")),
            B = map_dbl(mds, ~pluck(.x, "B")),
            Overall = map_dbl(mds, ~pluck(.x, "D")),
            Tscore = map2_dbl(B, W, ~ ..1 - ..2),
            A = map_dbl(mrpp, ~pluck(.x, "A")),
            p.A = map_dbl(mrpp, ~pluck(.x, "Pvalue")),
            statistic.mc = map_dbl(mc, ~pluck(.x, "statistic")),
            ses.mc = map_dbl(mc, ~pluck(.x, "ses")),
            p.mc = map_dbl(mc, ~pluck(.x, "p")),
             nperm = map_int(mc, ~as.integer(.x$nperm)),
             exact = map_lgl(mc, "exact")
  )

## temporal ####
tictoc::tic()
null_temporal <- arms_df |>
  filter(analysis == "temporal") |>
  select(-tax, -starts_with("ps")) |>
  mutate(
    rc = map(mat, ~rc_seeded(.x, seed = seed, null = "r1", nsimul = n_sim_null))
  )
tictoc::toc()

null_temporal_mat <- null_temporal |>
  select(-mat) |>
  mutate(
    pscheme = map(meta, ~ how(blocks = .x$`habitat`, within = Within(type = "free"), nperm = n_perm)),
    md = map2(rc, meta, ~ meandist(.x, .y$`stage`)),
    betadisper = map2(rc, meta, ~betadisper(d = .x, group = .y$`stage`, sqrt.dist = TRUE, add = "lingoes")),
    mrpp = pmap(list(rc, meta, pscheme), ~ mrpp_seeded(..1, ..2$`stage`, permutations = ..3, seed = seed)),
    cs = map(md, ~summary(.x) |> pluck("CS")),
    mc = pmap(list(rc, meta, pscheme), ~ mc_test(..1, ..2, stat_stage_within, control = ..3, seed = seed))
  )

null_temporal_mat$mc

# dispersion of the RC distances

# temporal summary
summary_temporal <- null_temporal_mat |>
  mutate(mds = map(md, summary)) |>
  transmute(analysis, fraction, stage, habitat,
    W = map_dbl(mds, ~pluck(.x, "W")),
    B = map_dbl(mds, ~pluck(.x, "B")),
    Overall = map_dbl(mds, ~pluck(.x, "D")),
    Tscore = map2_dbl(B, W, ~ ..1 - ..2),
    A = map_dbl(mrpp, ~pluck(.x, "A")),
    p.A = map_dbl(mrpp, ~pluck(.x, "Pvalue")),
    statistic.mc = map_dbl(mc, ~pluck(.x, "statistic")),
    ses.mc = map_dbl(mc, ~pluck(.x, "ses")),
    p.mc = map_dbl(mc, ~pluck(.x, "p")),
             nperm = map_int(mc, ~as.integer(.x$nperm)),
             exact = map_lgl(mc, "exact")
  )

## broad ####
tictoc::tic()
null_broad <- arms_df |>
  filter(analysis == "broad") |>
  select(-tax, -starts_with("ps")) |>
  mutate(
    rc = map(mat, ~rc_seeded(.x, seed = seed, null = "r1", nsimul = n_sim_null))
  )
tictoc::toc()

perm_broad_f <- function(meta, test){
  int <- stringr::str_detect(test, " x ")
  ps <- if(int == TRUE){
    how(nperm = n_perm)
  } else{
  blk <- stringr::str_extract(test, "\\w+")
  strata <- ifelse(blk == "habitat", "stage", "habitat")
  how(blocks = droplevels(meta[[strata]]), within = Within(type = "free"), nperm = n_perm)
  }
  return(ps)
}

bw_grp_f <- function(cols, meta) {
  if (length(cols) > 1) {
    interaction(meta[cols], drop = FALSE)  # generalizes to >2 columns
  } else {
    meta[[cols]]
  }
}

tests_lst <- list("habitat:pioneer", "habitat:mature", "stage:TURF", "stage:RUBBLE", "stage:CORAL", "stage x habitat")
facb_lst <- list("habitat", "habitat", "stage", "stage", "stage", c("stage","habitat"))
statb_lst <- list(stat_habitat, stat_habitat, stat_stage_within, stat_stage_within, stat_stage_within, stat_stage_by_habitat)

rcsub_f <- function(rc, meta, code){
  isint <- str_detect(code, " x ")
  if(!isint){
    fix <- str_extract(code, "^.*(?=\\:)")
    sub <- str_replace(code, ".*(?<=\\:)", "")
    fixcol <- ifelse(fix == "habitat", "stage", "habitat")
    tst_idx <- pull(meta, fixcol) == sub
    as.dist(as.matrix(rc)[tst_idx, tst_idx])
  } else {rc}
}

metasub_f <- function(rc, meta){
  lab <- labels(rc)
  meta[match(lab, meta$new_sample_code), , drop = FALSE]
}

# spatial comparisons within stages
# temporal comparisons within habitats

null_broad_mat <- null_broad |>
  select(-mat) |>
  mutate(
    test = map(as.list(fraction), ~tests_lst),
    g = map(as.list(fraction), ~facb_lst),
    stat_f = map(fraction, ~statb_lst)
  ) |>
  unnest(cols = c(test, g, stat_f)) |>
  mutate(
    test = map_chr(test, ~pluck(.x, 1)),
    rc_sub = pmap(list(rc, meta, test), \(rc, meta, code) rcsub_f(rc, meta, code)),
    meta_sub = map2(rc_sub, meta, metasub_f),
    g = map2(g, meta_sub, ~bw_grp_f(unlist(.x), .y)),
    pscheme = map2(meta_sub, test, ~perm_broad_f(.x, .y)),
    md = pmap(list(dat = rc_sub, meta = g), \(dat, meta) meandist(dist = dat, grouping = meta)),
    mrpp = pmap(list(dat = rc_sub, grp = g, perm = pscheme), \(dat, grp, perm) mrpp_seeded(d = dat, g = grp, permutations = perm, seed = seed)),
    cs = map(md, ~summary(.x) |> pluck("CS")),
    mc = pmap(list(d = rc_sub, meta = meta_sub, stat = stat_f, perm = pscheme), \(d, meta, stat, perm) mc_test(d, meta, stat = stat, control = perm, seed = seed))
  )

# exploratory: variance in stage shifts among habitats, not B - W or a conditional interaction test

# broad summary
summary_broad <- null_broad_mat |>
  mutate(mds = map(md, summary)) |>
  transmute(analysis, fraction, stage, habitat, test,
            W = map_dbl(mds, ~pluck(.x, "W")),
            B = map_dbl(mds, ~pluck(.x, "B")),
            Overall = map_dbl(mds, ~pluck(.x, "D")),
            Tscore = map2_dbl(B, W, ~ ..1 - ..2),
            A = map_dbl(mrpp, ~pluck(.x, "A")),
            p.A = map_dbl(mrpp, ~pluck(.x, "Pvalue")),
            statistic.mc = map_dbl(mc, ~pluck(.x, "statistic")),
            ses.mc = map_dbl(mc, ~pluck(.x, "ses")),
            p.mc = map_dbl(mc, ~pluck(.x, "p")),
             nperm = map_int(mc, ~as.integer(.x$nperm)),
             exact = map_lgl(mc, "exact")
  )

## merge summary tables ####

summary_all <- bind_rows(summary_spatial, summary_temporal, summary_broad) |>
  mutate(check_T = if_else(coalesce(test == "stage x habitat", FALSE),
                           NA, abs(Tscore - statistic.mc) < 1e-9))
summary_all

## supplementary table ####

restricted_tab <- bind_rows(summary_spatial, summary_temporal) |>
  mutate(stage = str_replace(stage, "Mature", "Late")) |>
  unite("sh", stage, habitat, na.rm = TRUE, remove = TRUE) |>
  rename(Fraction = "fraction") |>
  mutate(
    Test = glue::glue("{stringr::str_to_sentence(analysis)} ({stringr::str_to_sentence(sh)})")) |>
  select(Test, Fraction, B, W, statistic.mc, ses.mc, p.mc)

broad_tab <- summary_broad |>
  filter(test != "stage x habitat") |>
  rename(Fraction = "fraction") |>
  mutate(
    Test = str_replace_all(test, c("^habitat:" = "Spatial ", "^stage:" = "Temporal ")),
    Test = str_replace_all(Test, c("pioneer" = "(Pioneer)", "mature" = "(Late)")),
    Test = str_replace_all(Test, c("TURF" = "(TURF)", "RUBBLE" = "(RUBBLE)", "CORAL" = "(CORAL)")),
    Test = str_to_title(Test),
  ) |>
  select(Test, Fraction, B, W, statistic.mc, ses.mc, p.mc)

null_models_table <- left_join(restricted_tab, broad_tab, join_by(Test, Fraction), suffix = c("_res", "_brd"))

null_models_table
saveRDS(null_models_table, file.path(output_dir, "null_models_table.rds"))

## distance centroids ####

# mean distance between habitat centroids within each stage

stat_cent_stage <- function(dv, m, full = FALSE) {
  g  <- droplevels(interaction(m$stage, m$habitat, drop = TRUE))
  bd <- vegan::betadisper(dv, g, type = "centroid")

  euc_dist <- dist(bd$centroids)
  euc_mat  <- as.matrix(euc_dist)

  # match centroid groups to stages
  grp_stage  <- as.character(m$stage)[match(rownames(euc_mat), as.character(g))]
  is_pioneer <- grp_stage == "pioneer"
  is_mature  <- grp_stage == "mature"

  # within-stage pairs only (exclude diagonal and duplicates)
  ut        <- upper.tri(euc_mat)
  pio_pairs <- ut & outer(is_pioneer, is_pioneer, `&`)
  mat_pairs <- ut & outer(is_mature,  is_mature,  `&`)

  mean_pioneer <- mean(euc_mat[pio_pairs])
  mean_mature  <- mean(euc_mat[mat_pairs])
  stat         <- mean_mature - mean_pioneer

  if (full) {
    return(list(
      groups       = g,
      betadisper   = bd,
      centroid_dist = euc_mat,
      pioneer_pairs = pio_pairs,
      mature_pairs  = mat_pairs,
      mean_pioneer = mean_pioneer,
      mean_mature  = mean_mature,
      stat         = stat
    ))
  }
  stat
}

# Monte Carlo test for centroid distances
mc_test_centroids <-function(d, meta, stat, control, max_enum = 50000, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n  <- nrow(meta);
  np <- numPerms(n, control)
  if (np <= max_enum) {
    setComplete(control) <- TRUE; setMaxperm(control) <- max_enum
    P <- allPerms(n, control = control)            # excludes the observed order
  } else {
    P <- shuffleSet(n, control = control)
  }
  obs  <- stat(d, meta)
  null <- apply(P, 1, function(p) stat(d, meta[p, , drop = FALSE]))
  pdiv <- (sum(null >= obs - sqrt(.Machine$double.eps)) + 1) / (nrow(P) + 1)
  # include ties in the lower tail
  pcon <- (sum(null <= obs + sqrt(.Machine$double.eps)) + 1) / (nrow(P) + 1)
  structure(list(statistic = obs, null = null, nperm = nrow(P), exact = np <= max_enum,
                 p_conv = pcon, p_div = pdiv,
                 p_two = min(1, 2*min(pcon, pdiv)),
                 ses = (obs - mean(null)) / sd(null)),
            class = "mc_test")
}

cent_broad <- arms_df |>
  filter(analysis == "broad") |>
  select(analysis, fraction, mat, meta) |>
  mutate(
    hell = map(mat, ~vegdist(.x, "hellinger")),
    perm = map(meta, ~how(blocks = .x$`stage`, within = Within(type = "free"), nperm = n_perm)),
    mc = pmap(list(hell, meta, perm), \(d, meta, perm) mc_test_centroids(d, meta, stat = stat_cent_stage, control = perm, seed = seed))
  )

# centroid distances for Pioneer and Mature
mctr_dist <- map2(cent_broad$hell, cent_broad$meta, ~stat_cent_stage(.x, .y, full = TRUE))

# centroid summary
centroids_res <- tibble(fraction = cent_broad$fraction) |>
  mutate(
    Pioneer = map_dbl(mctr_dist, ~pluck(.x, "mean_pioneer")),
    Late = map_dbl(mctr_dist, ~pluck(.x, "mean_mature")),
    LP = Late - Pioneer,
    stat.mc = map_dbl(cent_broad$mc, ~ pluck(.x, "statistic")),
    p_conv.mc = map_dbl(cent_broad$mc, ~ pluck(.x, "p_conv")),
    p_div.mc = map_dbl(cent_broad$mc, ~ pluck(.x, "p_div")),
    p_two.mc = map_dbl(cent_broad$mc, ~ pluck(.x, "p_two")),
    nperm = map_int(cent_broad$mc, ~as.integer(.x$nperm)),
    exact = map_lgl(cent_broad$mc, "exact"),
    equal = abs(LP - stat.mc) < 1e-9
  )

centroids_res |> select(-stat.mc, -equal, -nperm, -exact) |>
  writexl::write_xlsx(file.path(project_root, "stage_centroids_stats.xlsx"))

## check lower-tail ties ####
centroid_p_check <- cent_broad |>
  transmute(
    fraction,
    check = map(mc, \(x) {
      tol <- sqrt(.Machine$double.eps)
      p_conv_inclusive <- (
        sum(x$null <= x$statistic + tol) + 1
      ) / (length(x$null) + 1)

      tibble(
        near_ties = sum(abs(x$null - x$statistic) <= tol),
        p_conv_saved = x$p_conv,
        p_conv_inclusive = p_conv_inclusive,
        p_two_saved = x$p_two,
        p_two_inclusive = min(1, 2 * min(p_conv_inclusive, x$p_div))
      )
    })
  ) |>
  unnest(check)

centroid_p_check

## save results ####

saveRDS(list(spatial = null_spatial_mat, temporal = null_temporal_mat,
             broad = null_broad_mat, centroids = cent_broad,
             summaries = summary_all, centroid_p_check = centroid_p_check,
             spatial_pairwise = spatial_pairwise),
        file.path(output_dir, "null_model_results.rds"))
saveRDS(centroids_res, file.path(output_dir, "centroids_res.rds"))
capture.output(sessionInfo(), file = file.path(output_dir, "null_models_sessionInfo.txt"))
