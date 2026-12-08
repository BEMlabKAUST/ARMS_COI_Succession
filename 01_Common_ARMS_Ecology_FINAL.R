
library(tidyverse)
library(phyloseq)
library(vegan)
library(conflicted)


## factors and palettes ####

frac_lev <- c("106um", "500um", "SES")
frac_labels <- c("106µm-500µm", "500µm-2000µm", "Sessile")

hab_lev <- c("TURF", "RUBBLE", "CORAL")
hab_labels <- c("Turf", "Rubble", "Coral")
hab_colors <- c("#8BC97C", "#E8B04F", "#D37E87")

stage_lev <- c("pioneer", "mature")
stage_labels <- c("Pioneer", "Mature")
stage_pch <- c(16, 17)


## habitat symbols ####

hab_png <- c(
  "img/TARMS_Turf_wbg.png",
  "img/TARMS_Rubble_wbg.png",
  "img/TARMS_Coral_wbg.png"
)

img_size <- 25

hab_img <- c(
  glue::glue("<img src='{hab_png[1]}' width='{img_size}'/>"),
  glue::glue("<img src='{hab_png[2]}' width='{img_size}'/>"),
  glue::glue("<img src='{hab_png[3]}' width='{img_size}'/>")
)


## plot theme ####

font_sz <- 13
ax_col <- "grey60"
ax_txt_col <- "black"
ptitle_col <- "grey40"

theme_jr <- theme(
  plot.margin        = margin(2, 2, 2, 2, "mm"),
  panel.background   = element_rect(fill = "white"),
  panel.grid.major   = element_blank(),
  panel.grid.minor   = element_blank(),
  panel.border       = element_rect(color = ax_col, fill = NA),
  axis.line          = element_line(color = ax_col),
  axis.ticks         = element_line(color = ax_col),
  axis.text          = element_text(size = font_sz - 5, color = ax_txt_col),
  axis.title         = ggtext::element_markdown(size = font_sz - 3, face = "bold", color = ax_txt_col),
  plot.title         = element_text(size = font_sz, face = "bold", color = ptitle_col),
  plot.subtitle      = element_text(size = font_sz - 4, face = "italic", color = ax_col),
  strip.background   = element_rect(fill = "grey95", color = ax_col),
  strip.text         = element_text(face = "bold", size = font_sz - 4),
  legend.position    = "bottom",
  legend.title       = element_text(size = font_sz - 4, face = "bold", color = ax_col),
  legend.text        = element_text(size = font_sz - 6, face = "bold", color = ax_txt_col)
)


## PCoA axis labels ####

axlabs_PCoA <- function(pcoob, ax) {
  cont <- pcoob$eig[ax] * 100 / sum(pcoob$eig)
  paste0("PCoA ", ax, " (", sprintf("%.1f", cont), "% of variation)")
}


## pairwise PERMANOVA ####

# function modified by JD Bakker
# https://uw.pressbooks.pub/appliedmultivariatestatistics/chapter/complex-models/

pairwise.adonis2 <- function(resp, fact, p.method = "none", nperm = 999) {
  require(vegan)
  resp <- as.matrix(resp)
  fact <- factor(fact)
  fun.p <- function(i, j) {
    fact2 <- droplevels(fact[as.numeric(fact) %in% c(i, j)])
    index <- which(fact %in% levels(fact2))
    resp2 <- as.dist(resp[index, index])
    result <- adonis2(resp2 ~ fact2, permutations = nperm, by = "terms")[1, "Pr(>F)"]
  }
  multcomp <- pairwise.table(fun.p, levels(fact), p.adjust.method = p.method)
  return(list(fact = levels(fact), p.value = multcomp, p.adjust.method = p.method))
}
