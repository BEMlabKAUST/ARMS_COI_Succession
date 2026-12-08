## C1P1 - null model and centroid tables ####

source("00_setup_paths_packages_FINAL.R")

library(flextable)
library(officer)

# results from Script 7
null_models_table <- readRDS(file.path(output_dir, "null_models_table.rds"))
centroids_res <- readRDS(file.path(output_dir, "centroids_res.rds"))

sig_alpha <- 0.05
spatial_rows <- 1:6
temporal_rows <- 7:15
p_cols <- c("p.mc_res", "p.mc_brd")
bw_cols <- c("B_res", "W_res", "statistic.mc_res",
             "B_brd", "W_brd", "statistic.mc_brd")
ses_cols <- c("ses.mc_res", "ses.mc_brd")

fraction_names <- c("106µm-500µm" = "106-500 µm",
                    "500µm-2000µm" = "500-2000 µm",
                    "Sessile" = "Sessile")

## null model table ####

# rle() needs character rather than factor
tbl_fmt <- null_models_table |>
  as.data.frame() |>
  mutate(across(c(Test, Fraction), as.character),
         Fraction = unname(fraction_names[Fraction]),
         ses.mc_brd = as.numeric(ses.mc_brd))

tbl_fmt
stopifnot(nrow(tbl_fmt) == max(temporal_rows),
          all(startsWith(tbl_fmt$Test[spatial_rows], "Spatial")),
          all(startsWith(tbl_fmt$Test[temporal_rows], "Temporal")),
          !anyNA(tbl_fmt[c("Test", "Fraction", p_cols)]),
          !anyDuplicated(tbl_fmt[c("Test", "Fraction")]))

stat_labels <- c("B", "W", "B-W", "SES", "p")
header_map <- data.frame(
  col_keys = c("Test", "Fraction", "B_res", "W_res", "statistic.mc_res",
               "ses.mc_res", "p.mc_res", "B_brd", "W_brd", "statistic.mc_brd",
               "ses.mc_brd", "p.mc_brd"),
  top = c("Test", "Fraction", rep("Restricted pool", 5), rep("Broad pool", 5)),
  bottom = c("Test", "Fraction", rep(stat_labels, 2))
)

grid_line <- fp_border(color = "black", width = 0.4)
group_line <- fp_border(color = "black", width = 0.85)
group_end <- head(cumsum(rle(tbl_fmt$Test)$lengths), -1)

ft <- flextable(tbl_fmt, col_keys = header_map$col_keys) |>
  set_header_df(mapping = header_map, key = "col_keys") |>
  merge_h(part = "header") |>
  merge_v(j = c("Test", "Fraction"), part = "header") |>
  colformat_double(j = bw_cols, digits = 3, na_str = "—", nan_str = "—") |>
  colformat_double(j = ses_cols, digits = 2, na_str = "—", nan_str = "—") |>
  colformat_double(j = p_cols, digits = 4, na_str = "—", nan_str = "—") |>
  flextable::font(fontname = "Times New Roman", part = "all") |>
  fontsize(size = 8, part = "all") |>
  padding(padding = 1.5, part = "all") |>
  align(align = "center", part = "all") |>
  valign(valign = "center", part = "all") |>
  bold(part = "header") |>
  italic(i = 2, j = p_cols, part = "header") |>
  width(j = c("Test", "Fraction"), width = 0.95) |>
  width(j = c(bw_cols, ses_cols), width = 0.40) |>
  width(j = p_cols, width = 0.51) |>
  set_table_properties(layout = "fixed") |>
  border_remove() |>
  border_outer(border = grid_line, part = "all") |>
  border_inner_h(border = grid_line, part = "body") |>
  border_inner_v(border = grid_line, part = "body") |>
  vline(i = 2, j = c(bw_cols, ses_cols), border = grid_line, part = "header") |>
  vline(j = c("Test", "Fraction", "p.mc_res"), border = group_line, part = "all") |>
  hline_bottom(part = "header", border = group_line) |>
  hline(i = group_end, border = group_line, part = "body") |>
  fix_border_issues()

# significant p-values
for (pc in p_cols) {
  sig_rows <- which(tbl_fmt[[pc]] < sig_alpha)
  if (length(sig_rows)) ft <- bold(ft, i = sig_rows, j = pc, part = "body")
}

ft
save_as_html(ft, path = file.path(project_root, "null_models_table.html"))
save_as_docx(ft, path = file.path(project_root, "null_models_table.docx"))
save_as_image(ft, path = file.path(project_root, "null_models_table.png"))

## centroid table ####

centroids_fmt <- centroids_res |>
  select(fraction, Pioneer, Late, LP) |>
  mutate(fraction = unname(fraction_names[as.character(fraction)]))

ft_centroids <- flextable(centroids_fmt) |>
  set_header_labels(fraction = "ARMS fraction", LP = "Late - Pioneer") |>
  colformat_double(j = c("Pioneer", "Late", "LP"), digits = 4) |>
  autofit()

ft_centroids
save_as_html(ft_centroids, path = file.path(project_root, "centroid_distances_table.html"))
save_as_docx(ft_centroids, path = file.path(project_root, "centroid_distances_table.docx"))
save_as_image(ft_centroids, path = file.path(project_root, "centroid_distances_table.png"))

capture.output(sessionInfo(), file = file.path(output_dir, "null_models_table_sessionInfo.txt"))
