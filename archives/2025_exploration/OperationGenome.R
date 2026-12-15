library(rentrez)

# -------- STEP 1. Search BioSample for groundwater/aquifer Pseudomonas
biosample_query <- 'Pseudomonas[Organism] AND (groundwater OR aquifer)'
biosample_res <- entrez_search(db="biosample", term=biosample_query, retmax=200)
cat("Found", biosample_res$count, "BioSamples\n")

# -------- STEP 2. Link BioSamples to assemblies
if(length(biosample_res$ids) == 0){
  stop("No BioSamples found. Try broadening your query.")
}

links <- entrez_link(dbfrom="biosample", id=biosample_res$ids, db="assembly")
assembly_ids <- unique(unlist(links$links$biosample_assembly))
cat("Linked to", length(assembly_ids), "assemblies\n")

# -------- STEP 3. Get accession numbers and FTP paths
asm_summ <- entrez_summary(db="assembly", id=assembly_ids)
# entrez_summary returns a list, convert to data.frame
asm_df <- do.call(rbind, lapply(asm_summ, function(x){
  data.frame(
    accession   = if(!is.null(x$accession))   x$accession   else NA,
    ftp_refseq  = if(!is.null(x$ftppath_refseq))  x$ftppath_refseq  else NA,
    ftp_genbank = if(!is.null(x$ftppath_genbank)) x$ftppath_genbank else NA,
    stringsAsFactors = FALSE
  )
}))
# -------- STEP 4. Download FASTA genomes
download_genomes <- function(asm_table, outdir="genomes"){
  if(!dir.exists(outdir)) dir.create(outdir)
  
  for(i in seq_len(nrow(asm_table))){
    acc <- asm_table$accession[i]
    ftp <- asm_table$ftp_genbank[i]
    if(ftp == "" || is.na(ftp)) ftp <- asm_table$ftp_refseq[i]
    
    if(ftp == "" || is.na(ftp)){
      message("No FTP link for ", acc)
      next
    }
    
    # Construct filename
    fname <- paste0(basename(ftp), "_genomic.fna.gz")
    url <- paste0(ftp, "/", fname)
    dest <- file.path(outdir, fname)
    
    if(!file.exists(dest)){
      message("Downloading: ", acc, " from ", url)
      tryCatch({
        download.file(url, dest, mode="wb", quiet=FALSE)
      }, error=function(e){
        message("Failed to download ", acc)
      })
    } else {
      message("Already downloaded: ", acc)
    }
  }
}

# -------- RUN the download
download_genomes(asm_df, outdir="Pseudomonas_groundwater_genomes")











