library(dplyr)
library(tibble)

# 1) Metabolites: use CHS metabolite names where available
res_met_tbl <- res_met %>%
  transmute(
    Omics   = "Metabolite",
    Feature = if_else(!is.na(Name) & Name != "", Name, feature_id),
    logFC   = logFC,
    p       = P.Value,
    padj    = Adj.P.Val
  )

# 2) Proteins: feature column already carries the protein ID/name (e.g., ADH4)
res_prot_tbl <- res_prot %>%
  transmute(
    Omics   = "Protein",
    Feature = feature,
    logFC   = logFC,
    p       = P.Value,
    padj    = Adj.P.Val
  )

# 3) Combine and sort (here by adjusted p-value, then p-value)
table3_raw <- bind_rows(res_met_tbl, res_prot_tbl) %>%
  arrange(padj, p)




# Helper: scientific notation with 2 decimals, like 1.25E+00
sci2 <- function(x) formatC(x, format = "e", digits = 2)

table3_display <- table3_raw %>%
  mutate(
    `log(Fold Change)`   = sci2(logFC),
    `p value`            = sci2(p),
    `Adjusted p value`   = sci2(padj)
  ) %>%
  select(
    Feature,
    `log(Fold Change)`,
    `p value`,
    `Adjusted p value`
  )

# Inspect first few rows
head(table3_display)


library(gt)

table3_gt <- table3_display %>%
  gt() %>%
  tab_header(
    title = md("**Table 3. Differential multi-omic features in CHS associated with MASLD based on limma model.**")
  ) %>%
  tab_footnote(
    footnote = "Positive log2 fold change indicates higher abundance in MASLD; negative indicates lower abundance.",
    locations = cells_column_labels(columns = `log(Fold Change)`)
  ) %>%
  tab_footnote(
    footnote = "Features were selected based on the DIABLO model trained on SOLAR data.",
    locations = cells_title(groups = "title")
  ) %>%
  tab_footnote(
    footnote = "All features were residualized using age, sex, education, and race/ethnicity.",
    locations = cells_title(groups = "title")
  )

table3_gt
