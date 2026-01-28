res_met
prot_export_min <- res_prot %>%
  transmute(
    Gene = feature,
    logFC = logFC
  )
prot_export_min <- prot_export_min %>%
  mutate(Gene = toupper(Gene))


#Do it in metaboanalyst next