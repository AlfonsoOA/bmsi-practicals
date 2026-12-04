# =============================================================================
# Systems Molecular Biology (BMSi) - practicals 3 and 4 on YOUR OWN computer
# =============================================================================
# Use it only if you do not work in GitHub Codespaces. Run it ONCE, at home, before
# Practical 3 (it can take 20-40 minutes the first time). In RStudio, Console:
#
#   source("https://raw.githubusercontent.com/AlfonsoOA/bmsi-practicals/main/scripts/install_local.R")
#
# What it does:
#   1. Checks R (4.3 or newer) and, on Windows, Rtools (the C++ compiler for PC3).
#   2. Installs every R package of PC3, PC4 and PC4b that is missing.
#   3. Downloads the data and the scripts of PC3 and PC4 into your BMSi folder:
#        Windows: C:/Users/<you>/BMSi     macOS/Linux: ~/BMSi
#      (files you already have are never overwritten).
#   4. Compiles a small Bayesian model to check that PC3 will work.
# At the end it prints a summary: everything must say OK.
# =============================================================================

options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = max(1200, getOption("timeout")))
REPO <- "https://raw.githubusercontent.com/AlfonsoOA/bmsi-practicals/main"
status <- list()
say <- function(...) cat("\n>>>", ..., "\n")

# ---- 1. R and the compiler ---------------------------------------------------
if (getRversion() < "4.3.0")
  stop("You have R ", getRversion(), ". Install R 4.3 or newer (cran.r-project.org), restart RStudio and run this again.")
status$R <- paste("OK (R", getRversion(), ")")
if (!requireNamespace("pkgbuild", quietly = TRUE)) install.packages("pkgbuild")
status$Compiler <- if (pkgbuild::has_build_tools(debug = FALSE)) "OK" else switch(Sys.info()[["sysname"]],
  Windows = "MISSING: install Rtools for your R version (cran.r-project.org/bin/windows/Rtools), restart RStudio and run this again",
  Darwin  = "MISSING: in the macOS Terminal run  xcode-select --install , restart RStudio and run this again",
  "MISSING: install the C++ compiler (e.g. sudo apt install build-essential), restart RStudio and run this again")

# ---- 2. Packages ---------------------------------------------------------------
pkgs <- c(
  # PC3
  "data.table", "ggplot2", "ggrepel", "pheatmap", "vegan", "ape", "UpSetR", "VennDiagram",
  "missForest", "pcaMethods", "impute", "imputeLCMD", "rstan", "future.apply", "Matrix",
  "MSstats", "clusterProfiler", "enrichplot", "GO.db",
  "BH", "StanHeaders", "RcppEigen", "RcppParallel",
  # PC4 and PC4b
  "tximport", "DESeq2", "edgeR", "limma", "fgsea", "AnnotationDbi", "BiocParallel", "readxl")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  say("Installing", length(missing), "packages (this is the long part):", paste(missing, collapse = ", "))
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing, update = FALSE, ask = FALSE)
}
still <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
status$Packages <- if (length(still)) paste("MISSING:", paste(still, collapse = ", "),
  "- run this script again; if they still fail, send the error to your teacher") else paste0("OK (", length(pkgs), " packages)")

# ---- 3. Data and scripts ---------------------------------------------------------
home <- if (.Platform$OS.type == "windows") Sys.getenv("USERPROFILE") else path.expand("~")
BMSI <- file.path(home, "BMSi")
dir.create(file.path(BMSI, "scripts"), recursive = TRUE, showWarnings = FALSE)
for (pc in c("PC3", "PC4")) {
  folder <- c(PC3 = "PC3_Proteomics", PC4 = "PC4_Enrichment")[[pc]]
  if (dir.exists(file.path(BMSI, folder))) { status[[pc]] <- paste0("OK (already in ", file.path(BMSI, folder), ")"); next }
  say("Downloading the data of", pc)
  zip <- file.path(tempdir(), paste0("ForStudents_", pc, ".zip"))
  ok <- tryCatch({
    download.file(paste0("https://github.com/AlfonsoOA/bmsi-practicals/raw/main/data/ForStudents_", pc, ".zip"), zip, mode = "wb")
    unzip(zip, exdir = BMSI, overwrite = FALSE); TRUE
  }, error = function(e) { message(conditionMessage(e)); FALSE })
  status[[pc]] <- if (ok && dir.exists(file.path(BMSI, folder))) paste0("OK (", file.path(BMSI, folder), ")") else
    "FAILED: download ForStudents_ from the virtual classroom and unzip it inside your BMSi folder"
}
for (s in c("PC3_Proteomics.R", "PC4_Enrichment.R", "PC4b_MOFA.R")) {
  f <- file.path(BMSI, "scripts", s)
  if (!file.exists(f)) try(download.file(paste0(REPO, "/scripts/", s), f, mode = "wb", quiet = TRUE), silent = TRUE)
}
status$Scripts <- if (all(file.exists(file.path(BMSI, "scripts", c("PC3_Proteomics.R", "PC4_Enrichment.R", "PC4b_MOFA.R")))))
  paste0("OK (", file.path(BMSI, "scripts"), ")") else "FAILED: download the scripts from the virtual classroom"

# ---- 4. Can this computer compile the Bayesian model of PC3? ---------------------------
if (requireNamespace("rstan", quietly = TRUE) && status$Compiler == "OK") {
  say("Compiling a test model (1-3 minutes)")
  status$Stan <- tryCatch({
    invisible(capture.output(rstan::stan_model(model_code = "parameters { real y; } model { y ~ normal(0, 1); }")))
    "OK"
  }, error = function(e) paste("FAILED:", conditionMessage(e)))
} else status$Stan <- "NOT TESTED (fix the compiler or rstan first)"

# ---- Memory --------------------------------------------------------------------------
ram <- tryCatch({
  if (.Platform$OS.type == "windows") {
    x <- system("wmic ComputerSystem get TotalPhysicalMemory", intern = TRUE)
    as.numeric(gsub("\\D", "", x[grepl("\\d", x)][1])) / 1024^3
  } else if (Sys.info()[["sysname"]] == "Darwin") as.numeric(system("sysctl -n hw.memsize", intern = TRUE)) / 1024^3
  else as.numeric(sub("\\D*(\\d+).*", "\\1", readLines("/proc/meminfo", 1))) / 1024^2
}, error = function(e) NA)
status$Memory <- if (is.na(ram)) "unknown" else if (ram >= 12) sprintf("OK (%.0f GB)", ram) else
  sprintf("%.0f GB: PC3 may be slow or fail; close every other program during the practical, or work with a classmate", ram)

cat("\n======================== SUMMARY ========================\n")
for (n in names(status)) cat(sprintf("  %-9s %s\n", n, status[[n]]))
cat("=========================================================\n")
cat("In the practical: open the script from", file.path(BMSI, "scripts"),
    "in RStudio and follow the protocol (skip its installation section).\n")
