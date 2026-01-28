

## ============================================
## NATURE-STYLE FIGURE: PANELS A–E
## ============================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(pROC)
  library(DiagrammeR)
  library(DiagrammeRsvg)
  library(rsvg)
  library(cowplot)
  library(mixOmics)
})

## -----------------------------------------------------------------
## 0. OUTPUT DIR + HELPER
## -----------------------------------------------------------------
figdir <- "figs_masld"
if (!dir.exists(figdir)) dir.create(figdir, recursive = TRUE)

gsave <- function(p, file, w = 6.5, h = 5, dpi = 320) {
  ggplot2::ggsave(filename = file.path(figdir, file),
                  plot = p, width = w, height = h, dpi = dpi)
}

## -----------------------------------------------------------------
## 1. GLOBAL NATURE-LIKE THEME & PALETTE
## -----------------------------------------------------------------
theme_nature <- function(base_size = 11){
  theme_minimal(base_size = base_size) %+replace%
    theme(
      text = element_text(family = "Helvetica", color = "#2e2e2e"),
      plot.title = element_text(face = "bold", size = base_size + 1,
                                hjust = 0, margin = margin(b = 4)),
      plot.subtitle = element_text(size = base_size - 1, hjust = 0),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.5, color = "black"),
      legend.title = element_text(size = base_size - 0.2),
      legend.text  = element_text(size = base_size - 0.4),
      legend.position = "right",
      panel.grid.major = element_line(color = "#e5e5e5", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "white", color = NA),
      strip.text = element_text(face = "bold", size = base_size),
      plot.margin = margin(6, 6, 6, 6)
    )
}

nature_pal <- c(
  Proteomics   = "#2C7BB6",
  Metabolomics = "#D7191C",
  Covariates   = "#FDAE61",
  DIABLO       = "#4CAF50"
)

## -----------------------------------------------------------------
## 2. PREP BASIC OBJECTS FROM EXISTING MODEL
## -----------------------------------------------------------------

## Binary outcome for CHS
if (!exists("true_binary")) {
  stopifnot(exists("Y_test"))
  true_binary <- as.numeric(as.character(Y_test))
}

## Helper to extract DIABLO loadings
extract_sel <- function(sel) {
  if (is.list(sel) && !is.data.frame(sel)) {
    nm  <- as.character(unlist(sel$name,  use.names = FALSE))
    val <- as.numeric(unlist(sel$value, use.names = FALSE))
  } else {
    nm  <- as.character(sel$name)
    val <- as.numeric(sel$value)
  }
  nm <- gsub("`", "", nm)
  list(names = nm, values = val)
}

sel_prot <- selectVar(final.diablo, comp = 1, block = "proteomics")$proteomics
sel_met  <- selectVar(final.diablo, comp = 1, block = "metabolomics")$metabolomics

prot <- extract_sel(sel_prot)
met  <- extract_sel(sel_met)

## Metabolite annotation key (assuming meta_anno has id, Name)
meta_key <- meta_anno %>%
  transmute(key = id, MetName = Name) %>%
  distinct()

## -----------------------------------------------------------------
## PANEL A – PIPELINE DIAGRAM (DiagrammeR → PNG → ggplot)
## -----------------------------------------------------------------
pA_gr <- grViz("
digraph G {

  graph [rankdir = LR, bgcolor=white, nodesep=0.45, ranksep=0.6]

  node [shape=box, style='rounded,filled', fontname='Helvetica',
        fillcolor='#f8f8f8', color='#A0A0A0', fontsize=12, margin='0.12,0.05']

  edge [color='#6f6f6f', arrowsize=0.6]

  train[label='Training (SOLAR)']
  valid[label='Validation (CHS)']
  prot[label='Proteomics']
  metab[label='Metabolomics']
  clin[label='Covariates']
  diablo[label='DIABLO\\nIntegration']
  tune[label='Hyperparameter\\ntuning']
  final[label='Final model']
  ext[label='External validation']

  {prot metab clin} -> diablo
  train -> diablo
  diablo -> tune -> final -> ext
  valid -> ext
}
")

# Save as PNG
svg_txt <- DiagrammeRsvg::export_svg(pA_gr)
rsvg::rsvg_png(charToRaw(svg_txt),
               file.path(figdir, "panelA_pipeline.png"),
               width = 1600, height = 600)

# Wrap PNG in a ggplot object so patchwork can use it
pA <- cowplot::ggdraw() +
  cowplot::draw_image(file.path(figdir, "panelA_pipeline.png"))
pA
## -----------------------------------------------------------------
## PANEL B – COMPONENT 1 LOADINGS BARPLOT
## -----------------------------------------------------------------

## Map metabolites to nice names
met_df <- tibble(raw = met$names) %>%
  mutate(
    key = sub("^X", "", gsub("`", "", raw))
  ) %>%
  left_join(meta_key, by = "key") %>%
  mutate(
    PlotName = if_else(!is.na(MetName) & MetName != "", MetName, key)
  )

prot_df <- tibble(raw = prot$names) %>%
  mutate(PlotName = str_to_title(raw))

imp_df <- bind_rows(
  tibble(
    Feature = met_df$PlotName,
    Loading = as.numeric(met$values),
    Block   = "Metabolomics"
  ),
  tibble(
    Feature = prot_df$PlotName,
    Loading = as.numeric(prot$values),
    Block   = "Proteomics"
  )
) %>%
  filter(!is.na(Loading)) %>%
  mutate(Feature = make.unique(str_wrap(Feature, width = 28)))

pB <- ggplot(imp_df,
             aes(x = reorder(Feature, Loading), y = Loading, fill = Block)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.1) +
  coord_flip() +
  facet_wrap(~ Block, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = nature_pal) +
  labs(title = "Component 1 loadings", x = NULL, y = "Loading") +
  theme_nature() +
  theme(legend.position = "none")

pB

## -----------------------------------------------------------------
## PANEL C – UNIVARIATE AUC DOTPLOT
## -----------------------------------------------------------------
calc_auc <- function(x, y) {
  r <- pROC::roc(response = y, predictor = x, quiet = TRUE)
  as.numeric(pROC::auc(r))
}

auc_prot <- sapply(sel_prot$name, function(f) calc_auc(prot_chs_res[, f], true_binary))
auc_met  <- sapply(sel_met$name,  function(f) calc_auc(met_chs_res[,  f], true_binary))

auc_df <- bind_rows(
  tibble(
    Feature_raw = sel_met$name,
    AUC         = auc_met,
    Block       = "Metabolomics"
  ),
  tibble(
    Feature_raw = sel_prot$name,
    AUC         = auc_prot,
    Block       = "Proteomics"
  )
) %>%
  mutate(
    Feature_raw = gsub("`", "", Feature_raw),
    key         = if_else(
      Block == "Metabolomics",
      gsub("`", "", sub("^X", "", Feature_raw)),
      Feature_raw
    )
  ) %>%
  left_join(meta_key, by = "key") %>%
  mutate(
    Feature = case_when(
      Block == "Metabolomics" & !is.na(MetName) & MetName != "" ~ MetName,
      Block == "Proteomics" ~ str_to_title(Feature_raw),
      TRUE ~ key
    )
  )

auc_df$Feature <- make.unique(auc_df$Feature)

pC <- auc_df %>%
  arrange(AUC) %>%
  mutate(Feature = factor(Feature, levels = Feature)) %>%
  ggplot(aes(x = AUC, y = Feature, colour = Block)) +
  geom_segment(aes(x = 0.5, xend = AUC, y = Feature, yend = Feature),
               linewidth = 0.55, alpha = 0.7) +
  geom_point(size = 2.7) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "#999999") +
  scale_colour_manual(values = nature_pal) +
  scale_x_continuous(limits = c(0.5, 1), expand = c(0.01, 0.01)) +
  labs(
    title = "Univariate predictive performance",
    x = "AUC", y = NULL
  ) +
  theme_nature() +
  theme(legend.position = "none")

pC
## -----------------------------------------------------------------
## PANEL D – HEATMAP OF SELECTED FEATURES (CHS)
## -----------------------------------------------------------------

# choose top K features per block by |loading|
Kp <- min(25, length(prot$names))
Km <- min(25, length(met$names))

ord_prot <- order(abs(prot$values), decreasing = TRUE)
ord_met  <- order(abs(met$values),  decreasing = TRUE)

top_prot <- prot$names[ord_prot][seq_len(Kp)]
top_met  <- met$names[ord_met][seq_len(Km)]

top_prot <- intersect(top_prot, colnames(prot_chs_res))
top_met  <- intersect(top_met,  colnames(met_chs_res))

Xh_list <- list(
  Metabolomics = as.matrix(met_chs_res[,  top_met,  drop = FALSE]),
  Proteomics   = as.matrix(prot_chs_res[, top_prot, drop = FALSE])
)

stopifnot(
  nrow(Xh_list$Metabolomics) == nrow(Xh_list$Proteomics),
  identical(rownames(Xh_list$Metabolomics),
            rownames(Xh_list$Proteomics))
)

Xh <- do.call(cbind, Xh_list)
Xh <- scale(Xh)
rownames(Xh) <- rownames(prot_chs_res)

block_map <- c(
  rep("Metabolomics", ncol(Xh_list$Metabolomics)),
  rep("Proteomics",   ncol(Xh_list$Proteomics))
)
block_df <- tibble(Feature = colnames(Xh), Block = block_map)

df_long <- as.data.frame(Xh) %>%
  rownames_to_column("Sample") %>%
  pivot_longer(-Sample, names_to = "Feature", values_to = "Z") %>%
  left_join(block_df, by = "Feature")

ann <- tibble(
  Sample = rownames(prot_chs_res),
  Class  = factor(true_binary,
                  levels = c(0, 1),
                  labels = c("Non-MASLD", "MASLD"))
)

sample_means <- df_long %>%
  group_by(Sample) %>%
  summarise(meanZ = mean(Z, na.rm = TRUE), .groups = "drop")

ord_samples <- ann %>%
  left_join(sample_means, by = "Sample") %>%
  arrange(Class, desc(meanZ)) %>%
  pull(Sample)

feature_loading <- bind_rows(
  tibble(Feature = top_met,  Block = "Metabolomics",
         Loading = met$values[match(top_met,  met$names)]),
  tibble(Feature = top_prot, Block = "Proteomics",
         Loading = prot$values[match(top_prot, prot$names)])
)

feat_order <- feature_loading %>%
  arrange(Block, desc(abs(Loading))) %>%
  pull(Feature) %>%
  unique()

df_long <- df_long %>%
  mutate(
    Sample  = factor(Sample, levels = ord_samples),
    Feature = factor(Feature, levels = feat_order)
  )

# cap Z range
z_lim <- 3
df_long$Z <- squish(df_long$Z, c(-z_lim, z_lim))

# rename specific metabolite IDs to nice labels (if present)
lookup <- c(
  "X164.07127_26.5" = "Epinephrine",
  "X232.05872_26.4" = "3-Methoxytyrosine",
  "X120.08066_27.2" = "Phenylethanolamine; Tyramine",
  "X116.07172_22.4" = "5-Aminopentanoate; Norvaline; Valine",
  "X115.04004_24.4" = "Alpha-ketoisovaleric acid"
)

df_long$Feature <- as.character(df_long$Feature)
df_long$Feature[df_long$Feature %in% names(lookup)] <-
  lookup[df_long$Feature[df_long$Feature %in% names(lookup)]]
df_long$Feature <- factor(df_long$Feature,
                          levels = unique(df_long$Feature))

pD <- ggplot(df_long, aes(x = Feature, y = Sample, fill = Z)) +
  geom_tile() +
  scale_fill_gradient2(
    name = "Z-score",
    low = "#2166AC", mid = "white", high = "#B2182B",
    limits = c(-z_lim, z_lim), oob = squish
  ) +
  facet_grid(. ~ Block, scales = "free_x", space = "free_x") +
  labs(title = "Expression patterns of DIABLO-selected features",
       x = NULL, y = NULL) +
  theme_nature(10) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7),
    axis.text.y = element_blank(),
    legend.position = "right",
    panel.grid = element_blank()
  )

pD

## --- Panel E: ROC, DIABLO vs covariates (fixed names) -----------------

# Covariate-only model
form_cov <- as.formula(masld_final ~ age + sex_new + edu_house_2cat)
glm_cov  <- glm(form_cov, data = solar_cov, family = binomial())

prob_cov <- predict(glm_cov, newdata = cov_chs, type = "response")
roc_cov  <- pROC::roc(response = true_binary, predictor = prob_cov, quiet = TRUE)
auc_cov  <- as.numeric(pROC::auc(roc_cov))

# DIABLO ROC already in roc_obj
auc_diablo <- as.numeric(pROC::auc(roc_obj))

# Legend labels (define ONCE and reuse)
label_diablo <- sprintf("Integrated (DIABLO), AUC = %.2f", auc_diablo)
label_cov    <- sprintf("Covariates only, AUC = %.2f", auc_cov)

roc_diablo_df <- tibble(
  fpr   = rev(1 - roc_obj$specificities),
  tpr   = rev(roc_obj$sensitivities),
  model = label_diablo
)

roc_cov_df <- tibble(
  fpr   = rev(1 - roc_cov$specificities),
  tpr   = rev(roc_cov$sensitivities),
  model = label_cov
)

roc_all <- bind_rows(roc_diablo_df, roc_cov_df)

pE <- ggplot(roc_all, aes(x = fpr, y = tpr, color = model)) +
  geom_line(linewidth = 1.1) +
  geom_abline(slope = 1, intercept = 0, color = "grey60", linetype = "dotted") +
  scale_color_manual(
    values = setNames(
      c(nature_pal["DIABLO"], "#5D5D5D"),
      c(label_diablo, label_cov)
    )
  ) +
  labs(
    title = "External ROC (CHS)",
    x = "False positive rate",
    y = "True positive rate",
    color = NULL
  ) +
  theme_nature() +
  theme(legend.position = "bottom")

pE

## -----------------------------------------------------------------
## 3. COMBINE ALL PANELS A–E INTO ONE FIGURE
## -----------------------------------------------------------------

final_fig <- (pA) /
  (pB | pC) /
  (pD | pE) +
  plot_annotation(tag_levels = "A", tag_suffix = ".")

ggsave(file.path(figdir, "Figure_MAIN_NATURE_STYLE.png"),
       final_fig, width = 18, height = 15, dpi = 320)
