# ==============================================================================
# SCRIPT 1: DADA2 PIPELINE & PHYLOSEQ OBJECT CONSTRUCTION
# ==============================================================================

# ------------------------------------------------------------------------------
# STEP 1: SET UP ENVIRONMENT & DIRECTORIES
# ------------------------------------------------------------------------------
# Set working directory to the Supersoakers dataset
setwd("H:/My Drive/Classes/Cure Lab Fall 2026/dataset/by_groups/Supersoakers")

# Load required packages
library(dada2)
library(phyloseq)
library(tidyverse)
library(DECIPHER) # Added for sequence alignment
library(phangorn) # Added for phylogenetic tree construction

# Create an output directory for the results
ss_out_dir <- "dada2_results_Supersoakers"
dir.create(ss_out_dir, showWarnings = FALSE)

# Update the path to point directly to the "data" subfolder
ss_path <- "data" 

# ------------------------------------------------------------------------------
# STEP 2: DADA2 PIPELINE (Filter, Trim, Infer, Merge, Chimera Removal)
# ------------------------------------------------------------------------------
# Get forward and reverse fastq filenames
ss_fnFs <- sort(list.files(ss_path, pattern="_R1.fastq.gz", full.names = TRUE))
ss_fnRs <- sort(list.files(ss_path, pattern="_R2.fastq.gz", full.names = TRUE))

# Extract sample names robustly (e.g., extracts "zr34943_12V4V4")
ss_sample.names <- gsub("_R1.fastq.gz", "", basename(ss_fnFs))

# Define file paths for filtered reads
ss_filtFs <- file.path(ss_path, "filtered", paste0(ss_sample.names, "_F_filt.fastq.gz"))
ss_filtRs <- file.path(ss_path, "filtered", paste0(ss_sample.names, "_R_filt.fastq.gz"))
names(ss_filtFs) <- ss_sample.names
names(ss_filtRs) <- ss_sample.names

# Filter and Trim (adjust truncLen as needed for your sequencing run)
ss_out <- filterAndTrim(ss_fnFs, ss_filtFs, ss_fnRs, ss_filtRs, truncLen=c(240,160),
                        maxN=0, maxEE=c(2,2), truncQ=2, rm.phix=TRUE,
                        compress=TRUE, multithread=FALSE) 

# Learn error rates
ss_errF <- learnErrors(ss_filtFs, multithread=FALSE)
ss_errR <- learnErrors(ss_filtRs, multithread=FALSE)

# Sample Inference
ss_dadaFs <- dada(ss_filtFs, err=ss_errF, multithread=FALSE)
ss_dadaRs <- dada(ss_filtRs, err=ss_errR, multithread=FALSE)

# Merge paired reads
ss_mergers <- mergePairs(ss_dadaFs, ss_filtFs, ss_dadaRs, ss_filtRs, verbose=TRUE)

# Construct sequence table & Remove chimeras
ss_seqtab <- makeSequenceTable(ss_mergers)
ss_seqtab.nochim <- removeBimeraDenovo(ss_seqtab, method="consensus", multithread=FALSE, verbose=TRUE)

# ------------------------------------------------------------------------------
# STEP 3: ASSIGN TAXONOMY
# ------------------------------------------------------------------------------
# Set path for SILVA database download
ss_silva_path <- "../../silva_nr99_v138.1_train_set.fa.gz"

# Download the database if it doesn't already exist
if (!file.exists(ss_silva_path)) {
  cat("Downloading SILVA v138.1 training database...\n")
  options(timeout = 600)
  download.file(
    url = "https://zenodo.org/record/4587955/files/silva_nr99_v138.1_train_set.fa.gz?download=1",
    destfile = ss_silva_path, mode = "wb"
  )
}

# Assign Taxonomy
ss_taxa <- assignTaxonomy(ss_seqtab.nochim, ss_silva_path, multithread=FALSE)

# ------------------------------------------------------------------------------
# STEP 3.5: GENERATE PHYLOGENETIC TREE
# ------------------------------------------------------------------------------
cat("Aligning sequences and building phylogenetic tree (this may take a few minutes)...\n")

# Get the sequences from the sequence table
ss_seqs <- getSequences(ss_seqtab.nochim)
names(ss_seqs) <- ss_seqs # Set names to the sequences themselves

# Perform Multiple Sequence Alignment
ss_alignment <- AlignSeqs(DNAStringSet(ss_seqs), anchor = NA, verbose = FALSE)

# Convert alignment to phangorn format
ss_phang_align <- phyDat(as(ss_alignment, "matrix"), type = "DNA")

# Compute pairwise distances and build a starting Neighbor-Joining tree
ss_dm <- dist.ml(ss_phang_align)
ss_treeNJ <- NJ(ss_dm)

# Fit a maximum likelihood tree using the GTR model
ss_fit = pml(ss_treeNJ, data = ss_phang_align)
ss_fitGTR <- optim.pml(ss_fit, model = "GTR", optInv = TRUE, optGamma = TRUE,
                       rearrangement = "stochastic", control = pml.control(trace = 0))

# ------------------------------------------------------------------------------
# STEP 4: LOAD METADATA & STANDARDIZE
# ------------------------------------------------------------------------------
# Load the metadata specifically for Supersoakers
ss_meta_path <- "sample.metadata.csv"
ss_meta_df <- read.csv(ss_meta_path, stringsAsFactors = FALSE)

# Handle potential tab-separated issues
if (ncol(ss_meta_df) == 1) {
  ss_meta_df <- read.csv(ss_meta_path, sep = "\t", stringsAsFactors = FALSE)
}
names(ss_meta_df) <- trimws(names(ss_meta_df))

# Dynamically find the sample ID column and set as row names
ss_id_col <- grep("sample_id|sampleid", names(ss_meta_df), ignore.case = TRUE, value = TRUE)[1]
if (!is.na(ss_id_col)) {
  rownames(ss_meta_df) <- ss_meta_df[[ss_id_col]]
}

# Standardize the 'treatment' column to 'Treatment' (capitalized) for downstream scripts
ss_treat_col <- grep("^treatment$", names(ss_meta_df), ignore.case = TRUE, value = TRUE)[1]
if (!is.na(ss_treat_col)) {
  ss_meta_df$Treatment <- ss_meta_df[[ss_treat_col]]
} else {
  warning("Could not find 'treatment' column in metadata.")
}

# ------------------------------------------------------------------------------
# STEP 5: CONSTRUCT & SAVE PHYLOSEQ OBJECT
# ------------------------------------------------------------------------------
# Build the phyloseq object, now including the phylogenetic tree!
ss_ps <- phyloseq(
  otu_table(ss_seqtab.nochim, taxa_are_rows = FALSE),
  sample_data(ss_meta_df),
  tax_table(ss_taxa),
  phy_tree(ss_fitGTR$tree)
)

cat("\n--- SUPERSOAKERS PHYLOSEQ OBJECT SUMMARY ---\n")
print(ss_ps)

# Save the finalized phyloseq object for Script 2
ss_output_file <- file.path(ss_out_dir, "Supersoakers_phyloseq_obj.rds")
saveRDS(ss_ps, ss_output_file)