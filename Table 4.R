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


