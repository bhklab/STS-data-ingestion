suppressPackageStartupMessages({
  library(data.table)
  library(SummarizedExperiment)
  library(PharmacoGx)
  library(miRBaseConverter)
  library(reshape2)
})
# -------------------------------------------------------------------------
# Config
# -------------------------------------------------------------------------

PRISM_PATH <- "extraction/data/raw/preclinical/PSet_PRISM.rds"
STS_CELL_LINE_PATH <- "extraction/data/raw/preclinical/All_PSets_sarcoma_cell_line_QC.csv"

OUT_DIR <- "extraction/data/proc/preclinical/PRISM/v2"

# Original criteria are now audit-only.
# They DO NOT control the final extraction set anymore.
TARGET_CELL_LINES_RAW <- paste0(
  "CHSA8926|GI-1|RD|Rh41|SKN|TE 125.T|105KC|GCT|KYM-1|Rh18|",
  "SKN|SW872|Aska-SS|GCT|Hs 819.T|OUMS-27|Rh30|SF539|SKN"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)




#extract and setup cell line information from the MCLP pset object
filter_cell_lines <- function(pset) {

  qc_cell_lines <- read.csv(STS_CELL_LINE_PATH, stringsAsFactors = FALSE)
  qc_cell_lines <- qc_cell_lines[qc_cell_lines$mod_tissueid == "Soft Tissue", ]
  
  if ("sample" %in% slotNames(pset)) {
    sample_info <- pset@sample
  } else {
    sample_info <- pset@colData
  }

  cols_to_check <- c('cell_line', 'sampleid')
  cell_line_column <- NULL

  for (col in cols_to_check) {
    if (col %in% colnames(sample_info)) {
      cell_line_column <- col
      break
    }
  }

  if (is.null(cell_line_column)) {
    stop("No cell line column found in the pset object.")
  }

  cell_line_table <- qc_cell_lines[tolower(qc_cell_lines$cell_line) %in% tolower(sample_info[[cell_line_column]]), c('cell_line', 'tissueid', 'mod_tissueid', 'Cellosaurus.Accession.id', 'cellosaurus.category', 'cellosaurus.sex', 'cellosaurus.age')]

  colnames(cell_line_table) <- c('cell_line_name', 'tissueid', 'mod_tissueid', 'accession', 'category', 'sex', 'age')
  #trim whitespace and keep integer prefix from age to get proper age value
  cell_line_table$age <- as.integer(sub("^([0-9]+).*$", "\\1", trimws(cell_line_table$age)))

  return(cell_line_table[!duplicated(cell_line_table$cell_line_name), ])

    
}

#Construct sample table from the filtered cell line dataframe
create_sample_table <- function(cell_line_dataframe, pset) {

    sample_id <- "PRISM.sampleid"

    merged_df <- merge(cell_line_dataframe, pset@sample, by.x = "cell_line_name", by.y = 'sampleid', all.x = TRUE)
    
    
    sample_table <- data.frame(
        id = merged_df[[sample_id]],
        cell_line_name = merged_df$cell_line_name,
        stringsAsFactors = FALSE
    )
    sample_table$id <- paste0("PRISM_", sample_table$id)
    return(sample_table)

}



#Read PRISM pset object
prism_pset <- readRDS(PRISM_PATH)

#Update object if necessary
prism_pset <- updateObject(prism_pset)

#Filter cell lines and create cell line table
filtered_cell_line_table <- filter_cell_lines(prism_pset)

#Create sample table
sample_table <- create_sample_table(filtered_cell_line_table, prism_pset)

#Retrieve original criteria cell lines for audit purposes not in the final extraction set
original_criteria_cell_lines <- tolower(unlist(strsplit(TARGET_CELL_LINES_RAW, "\\|")))
original_criteria_cell_lines_not_in_final_set <- setdiff(original_criteria_cell_lines, tolower(filtered_cell_line_table$cell_line_name))
#write original criteria cell lines not in final extraction set to CSV for audit purposes
write.csv(original_criteria_cell_lines_not_in_final_set, paste0(OUT_DIR, "/original_criteria_cell_lines_not_in_final_set.csv"), row.names = FALSE)


#Write cell line table to CSV
write.csv(filtered_cell_line_table, paste0(OUT_DIR, "/pre_clinical_cell_line.csv"), row.names = FALSE)


#Write sample table to CSV
write.csv(sample_table, paste0(OUT_DIR, "/pre_clinical_sample.csv"), row.names = FALSE)