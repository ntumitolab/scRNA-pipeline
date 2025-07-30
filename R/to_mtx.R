# Function to install packages if not already installed
install_if_missing <- function(packages) {
  for (pkg in packages) {
    if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
      message(paste("Installing", pkg, "..."))
      if (pkg %in% c("DropletUtils", "Seurat")) {
        # Install from Bioconductor for DropletUtils, CRAN for Seurat
        if (pkg == "DropletUtils") {
          if (!requireNamespace("BiocManager", quietly = TRUE)) {
            install.packages("BiocManager")
          }
          BiocManager::install("DropletUtils")
        } else {
          install.packages(pkg)
        }
      } else {
        install.packages(pkg)
      }
      library(pkg, character.only = TRUE)
    }
  }
}

# Function to process Seurat object
process_seurat_object <- function(folder = "./data", file_name = "CD4_Regresscc_obj") {
  # Install required packages if missing
  required_packages <- c("DropletUtils", "Seurat")
  install_if_missing(required_packages)
  
  # Validate inputs
  if (!dir.exists(folder)) {
    stop(paste("Directory does not exist:", folder))
  }
  
  input_file <- file.path(folder, sprintf("%s.rds", file_name))
  if (!file.exists(input_file)) {
    stop(paste("Input file does not exist:", input_file))
  }
  
  # Read Seurat object
  message(paste("Reading Seurat object from:", input_file))
  seuratObj <- readRDS(input_file)
  
  # Validate Seurat object
  if (!inherits(seuratObj, "Seurat")) {
    stop("Input file does not contain a valid Seurat object")
  }
  
  if (!"RNA" %in% names(seuratObj@assays)) {
    stop("Seurat object does not contain RNA assay")
  }
  
  # Create output directory for 10x format
  output_file <- file.path(folder, file_name)
    
  # Write 10x format counts
  message(paste("Writing 10x counts to:", output_file))
  write10xCounts(
    path = output_file,
    type = "sparse",
    x = seuratObj@assays$RNA$counts
  )
  
  # Write metadata
  meta_file <- file.path(folder, sprintf("%s_meta.csv", file_name))
  message(paste("Writing metadata to:", meta_file))
  write.csv(seuratObj@meta.data, meta_file, row.names = TRUE)
  
  message("Processing completed successfully!")
  return(invisible(TRUE))
}

# Command line argument parsing (optional)
parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  
  if (length(args) == 0) {
    return(list(folder = "./data", file_name = "CD4_Regresscc_obj"))
  } else if (length(args) == 1) {
    return(list(folder = "./data", file_name = args[1]))
  } else if (length(args) == 2) {
    return(list(folder = args[2], file_name = args[1]))
  } else {
    stop("Too many arguments. Usage: Rscript script.R [file_name] [folder]")
  }
}

# Main execution
main <- function() {
  # Parse command line arguments or use interactive input
  if (interactive()) {
    # Interactive mode - you can modify these defaults or prompt for input
    cat("Running in interactive mode...\n")
    cat("Default folder: './data'\n")
    cat("Default file_name: 'CD4_Regresscc_obj'\n")
    
    # Uncomment the following lines to prompt for user input:
    # folder <- readline(prompt = "Enter folder path (press Enter for './data'): ")
    # if (folder == "") folder <- "./data"
    # file_name <- readline(prompt = "Enter file name (press Enter for 'CD4_Regresscc_obj'): ")
    # if (file_name == "") file_name <- "CD4_Regresscc_obj"
    
    folder <- "./data"
    file_name <- "CD4_Regresscc_obj"
  } else {
    # Command line mode
    args <- parse_args()
    folder <- args$folder
    file_name <- args$file_name
  }
  
  # Process the Seurat object
  process_seurat_object(folder, file_name)
}

# Run main function
if (!interactive() || TRUE) {  # Change to FALSE if you don't want auto-execution in interactive mode
  main()
}