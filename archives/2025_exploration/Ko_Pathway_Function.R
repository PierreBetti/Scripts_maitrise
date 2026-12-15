# Install KEGGREST if not already installed
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("KEGGREST")


library(KEGGREST)

# Get KO to pathway links
ko_path_links <- keggLink("pathway", "ko")

# Convert to data frame
mapping <- data.frame(
  KO_ID = sub("ko:", "", names(ko_path_links)),
  Pathway_ID = sub("path:", "", ko_path_links),
  stringsAsFactors = FALSE
)

# Get pathway names
pathways <- keggList("pathway")
pathway_df <- data.frame(
  Pathway_ID = sub("path:", "", names(pathways)),
  Pathway_Name = as.character(pathways),
  stringsAsFactors = FALSE
)

# Merge to get KO -> pathway name mapping
mapping_full <- merge(mapping, pathway_df, by = "Pathway_ID")

# Optional: View first rows
head(mapping_full)

# Save to CSV if you want
write.csv(mapping_full, "KO_to_Pathway_Mapping.csv", row.names = FALSE)


# getting the functions

library(KEGGREST)

# Get KO descriptions (KO ID and function)
ko_desc <- keggList("ko")

# Convert to data frame
ko_desc_df <- data.frame(
  KO_ID = sub("ko:", "", names(ko_desc)),
  Function = as.character(ko_desc),
  stringsAsFactors = FALSE
)

# KO -> Pathway mapping (as before)
ko_path_links <- keggLink("pathway", "ko")
mapping <- data.frame(
  KO_ID = sub("ko:", "", names(ko_path_links)),
  Pathway_ID = sub("path:", "", ko_path_links),
  stringsAsFactors = FALSE
)

# Pathway names
pathways <- keggList("pathway")
pathway_df <- data.frame(
  Pathway_ID = sub("path:", "", names(pathways)),
  Pathway_Name = as.character(pathways),
  stringsAsFactors = FALSE
)

# Merge pathway names
mapping_full <- merge(mapping, pathway_df, by = "Pathway_ID")

# KO descriptions
ko_desc <- keggList("ko")
ko_desc_df <- data.frame(
  KO_ID = sub("ko:", "", names(ko_desc)),
  Function = as.character(ko_desc),
  stringsAsFactors = FALSE
)

# Merge KO descriptions into mapping
final_mapping <- merge(mapping_full, ko_desc_df, by = "KO_ID")

# View first rows
head(final_mapping)
str(final_mapping)

# Save to CSV
write.csv(final_mapping, "KO_Pathway_Function.csv", row.names = FALSE, quote = TRUE)

