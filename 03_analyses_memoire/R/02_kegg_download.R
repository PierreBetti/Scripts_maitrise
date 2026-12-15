# ============================================================================
#  02_kegg_download.R
# ============================================================================

cat("\n------------------------------------------------------------------\n 02_kegg_download.R\n------------------------------------------------------------------\n")

# ==============================================================================
# KEGG DOWNLOAD
# ==============================================================================

DOWNLOAD_KEGG <- TRUE

if (DOWNLOAD_KEGG) {
  cat("Fetching Pseudomonas genome list from KEGG...\n")
  kegg_list_url <- "https://rest.kegg.jp/list/organism"
  response      <- tryCatch(readLines(kegg_list_url), error = function(e) NULL)
  if (is.null(response)) stop("Could not reach KEGG API. Check your internet connection.")
  
  org_df <- do.call(rbind, lapply(strsplit(response, "\t"), function(x) {
    if (length(x) >= 3) data.frame(T_number=x[1], org_code=x[2], name=x[3], stringsAsFactors=FALSE)
    else NULL
  }))
  pseudo_df <- org_df[grepl("Pseudomonas", org_df$name, ignore.case=TRUE), ]
  cat("Pseudomonas genomes found:", nrow(pseudo_df), "\n")
  
  cat("Downloading KO profiles (this may take several minutes)...\n")
  ko_list <- list(); failed <- c(); n <- nrow(pseudo_df)
  for (i in seq_len(n)) {
    org <- pseudo_df$org_code[i]
    raw <- tryCatch(readLines(paste0("https://rest.kegg.jp/link/ko/", org), warn=FALSE), error=function(e) NULL)
    if (is.null(raw) || length(raw) == 0) { failed <- c(failed, org); next }
    ko_ids <- sub("ko:", "", sub(".*\t", "", raw))
    ko_ids <- ko_ids[grepl("^K\\d+$", ko_ids)]
    if (length(ko_ids) > 0) {
      kc <- as.data.frame(table(ko_ids)); names(kc) <- c("ko","count")
      kc$sample <- paste0(org, "_KEGG"); ko_list[[org]] <- kc
    }
    if (i %% 10 == 0) cat("  Downloaded", i, "/", n, "\n")
    Sys.sleep(0.3)
  }
  cat("Download complete:", length(ko_list), "genomes,", length(failed), "failed\n")
  
  cat("Fetching genome metadata...\n")
  clinical_kw <- "clinical|hospital|patient|blood|lung|infection|wound|human|medical|sputum|urine|burn|nosocomial|pathogen|virulence"
  meta_list   <- list()
  for (i in seq_along(names(ko_list))) {
    org   <- names(ko_list)[i]
    t_num <- pseudo_df$T_number[pseudo_df$org_code == org]
    raw   <- tryCatch(readLines(paste0("https://rest.kegg.jp/get/genome:", t_num), warn=FALSE), error=function(e) NULL)
    if (is.null(raw)) next
    gf <- function(field) { l <- raw[grepl(paste0("^",field), raw)]; if (!length(l)) return(NA); trimws(sub(paste0("^",field,"\\s+"),"",l[1])) }
    meta_list[[org]] <- data.frame(sample=paste0(org,"_KEGG"), org_code=org,
                                   organism=pseudo_df$name[pseudo_df$org_code==org],
                                   definition=gf("DEFINITION"), comment=gf("COMMENT"), stringsAsFactors=FALSE)
    if (i %% 20 == 0) cat("  Metadata:", i, "/", length(ko_list), "\n")
    Sys.sleep(0.3)
  }
  meta_df_kegg <- dplyr::bind_rows(meta_list)
  
  meta_df_kegg <- meta_df_kegg %>%
    mutate(
      Species = stringr::str_extract(organism, "^\\S+\\s+\\S+"),
      text    = paste(definition, comment),
      Habitat = dplyr::case_when(
        grepl(clinical_kw, text, ignore.case=TRUE) ~ "clinical",
        grepl("soil|rhizosphere|rhizo|plant|root|sediment|compost|agricultural|forest|leaf|phyllosphere", text, ignore.case=TRUE) ~ "soil/rhizosphere",
        grepl("water|aquatic|lake|river|stream|marine|ocean|sea|groundwater|aquifer|spring|freshwater|subsurface", text, ignore.case=TRUE) ~ "water/aquifer",
        grepl("air|atmosphere|aerosol|indoor", text, ignore.case=TRUE) ~ "air",
        TRUE ~ "other/unknown"
      ),
      Source = "KEGG_isolate", Season = NA_character_
    ) %>% select(-text)
  
  cat("Habitat distribution BEFORE filtering:\n"); print(table(meta_df_kegg$Habitat))
  meta_df_kegg <- meta_df_kegg %>% filter(!Habitat %in% c("clinical","air","other/unknown"))
  ko_list      <- ko_list[names(ko_list) %in% meta_df_kegg$org_code]
  cat("Habitat distribution AFTER filtering:\n");  print(table(meta_df_kegg$Habitat))
  
  kegg_matrix <- dplyr::bind_rows(ko_list) %>%
    tidyr::pivot_wider(names_from=sample, values_from=count, values_fill=0)
  writexl::write_xlsx(list(KO_matrix=kegg_matrix),  "KEGG_pseudomonas_KO_matrix.xlsx")
  writexl::write_xlsx(list(metadata=meta_df_kegg),  "KEGG_pseudomonas_metadata.xlsx")
  cat("Saved KEGG_pseudomonas_KO_matrix.xlsx and KEGG_pseudomonas_metadata.xlsx\n")
  cat("Set DOWNLOAD_KEGG <- FALSE to skip this step next time.\n")
  
} else {
  if (!file.exists("KEGG_pseudomonas_KO_matrix.xlsx") || !file.exists("KEGG_pseudomonas_metadata.xlsx")) {
    stop("KEGG files not found. Set DOWNLOAD_KEGG <- TRUE and re-run to download them.")
  }
  cat("KEGG files found on disk, skipping download.\n")
}

