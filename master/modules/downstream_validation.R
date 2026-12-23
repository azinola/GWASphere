# =============================================================================
# modules/downstream_validation.R
#
# Checks the inputs of the Post-GWAS (downstream) form before launch:
#   1. REGENIE results  (.regenie.gz in the folder or in <folder>/results)
#   2. Output directory
#   3. PLINK reference  (single merged file or per-chromosome files)
#   4. MAGMA            (binary, gene location, gene sets, GTEx)    if enabled
#   5. Novelty/PubMed   (GWAS Catalog, trait map or trait string)   if enabled
#
# validate_downstream_inputs() returns a data.frame with one row per check:
#   section, item, status ("ok" / "warn" / "error"), message
# "error" = the pipeline would fail; "warn" = it runs, but check the result.
# =============================================================================

# Same rule as run_pipeline.sh: the folder itself, or its results/ subfolder
resolve_regenie_input_dir <- function(input_dir) {
  d <- sub("/+$", "", input_dir)
  for (cand in c(d, file.path(d, "results"))) {
    files <- Sys.glob(file.path(cand, "*.regenie.gz"))
    if (length(files) > 0) return(list(dir = cand, files = files))
  }
  list(dir = NULL, files = character(0))
}

# Header (column names) of the trait map, for the accepted formats
read_trait_map_dv <- function(path) {
  ext <- tolower(tools::file_ext(path))
  switch(ext,
    xlsx = , xls = as.data.frame(readxl::read_excel(path, col_types = "text")),
    csv          = utils::read.csv(path, sep = ",",  colClasses = "character", check.names = FALSE),
    tsv = , txt  = utils::read.delim(path, sep = "\t", colClasses = "character", check.names = FALSE),
    stop("unsupported extension '.", ext, "' (accepted: .xlsx, .csv, .tsv, .txt)")
  )
}

# Which of the given strings occur in a (large) text file: one fast grep pass
strings_in_file <- function(strings, file, ignore_case = FALSE) {
  strings <- unique(strings[!is.na(strings) & nzchar(strings)])
  if (length(strings) == 0) return(character(0))
  pat <- tempfile(); on.exit(unlink(pat))
  writeLines(strings, pat)
  args <- c("-o", "-F", if (ignore_case) "-i", "-f", pat, file)
  found <- suppressWarnings(system2("grep", args, stdout = TRUE, stderr = FALSE))
  if (ignore_case) strings[tolower(strings) %in% tolower(unique(found))]
  else intersect(strings, unique(found))
}

validate_downstream_inputs <- function(p) {
  checks <- list()
  add <- function(section, item, status, message) {
    checks[[length(checks) + 1]] <<- data.frame(
      section = section, item = item, status = status, message = message,
      stringsAsFactors = FALSE)
  }
  has <- function(x) !is.null(x) && length(x) == 1 && !is.na(x) && nzchar(trimws(x))
  regenie_traits <- character(0)

  # ---- 1. REGENIE results ---------------------------------------------------
  if (!has(p$input_dir)) {
    add("REGENIE results", "Input directory", "error", "Not set.")
  } else if (!dir.exists(p$input_dir)) {
    add("REGENIE results", "Input directory", "error", paste("Folder not found:", p$input_dir))
  } else {
    r <- resolve_regenie_input_dir(p$input_dir)
    if (length(r$files) == 0) {
      add("REGENIE results", ".regenie.gz files", "error",
          paste0("No .regenie.gz files in ", p$input_dir, " or in ", file.path(p$input_dir, "results")))
    } else {
      regenie_traits <- sub("\\.regenie\\.gz$", "", basename(r$files))
      add("REGENIE results", ".regenie.gz files", "ok",
          paste0(length(r$files), " file(s) in ", r$dir, ": ",
                 paste(head(regenie_traits, 10), collapse = ", "),
                 if (length(regenie_traits) > 10) ", ..." else ""))
      empty <- r$files[file.size(r$files) == 0]
      if (length(empty) > 0)
        add("REGENIE results", ".regenie.gz files", "error",
            paste("Empty file(s):", paste(basename(empty), collapse = ", ")))
    }
  }

  # ---- 2. Output directory --------------------------------------------------
  if (!has(p$out_dir)) {
    add("Output", "Output directory", "error", "Not set.")
  } else {
    existing <- p$out_dir
    while (!dir.exists(existing) && dirname(existing) != existing) existing <- dirname(existing)
    if (file.access(existing, 2) != 0) {
      add("Output", "Output directory", "error", paste("No write permission in", existing))
    } else if (dir.exists(p$out_dir) && length(list.files(p$out_dir)) > 0) {
      add("Output", "Output directory", "warn",
          paste("Already exists and is not empty: existing results may be overwritten.", p$out_dir))
    } else {
      add("Output", "Output directory", "ok", p$out_dir)
    }
  }

  # ---- 3. PLINK reference ---------------------------------------------------
  if (!has(p$ref_prefix)) {
    add("PLINK reference", "Reference prefix", "error", "Not set.")
  } else {
    exts <- c(".bed")
    single <- paste0(p$ref_prefix, exts)
    if (file.exists(single[1])) {
      miss <- single[!file.exists(single)]
      if (length(miss) == 0) add("PLINK reference", "Single merged file", "ok", paste0(p$ref_prefix, ".bed"))
      else add("PLINK reference", "Single merged file", "error", paste("Missing:", paste(miss, collapse = ", ")))
    } else {
      chr_ok <- vapply(1:22, function(chr) all(file.exists(paste0(p$ref_prefix, chr, exts))), logical(1))
      if (!any(chr_ok)) {
        add("PLINK reference", "Reference files", "error",
            paste0("Neither ", p$ref_prefix, ".bed nor per-chromosome files (",
                   basename(p$ref_prefix), "1.bed ... ", basename(p$ref_prefix), "22.bed) found."))
      } else if (!all(chr_ok)) {
        add("PLINK reference", "Per-chromosome files", "warn",
            paste0("Complete .bed missing for chromosome(s): ",
                   paste(which(!chr_ok), collapse = ", "),
                   ". Loci on those chromosomes cannot be clumped."))
      } else {
        add("PLINK reference", "Per-chromosome files", "ok",
            paste0(p$ref_prefix, "1-22 .bed"))
      }
    }
  }

  # ---- 4. MAGMA -------------------------------------------------------------
  if (isTRUE(p$run_magma)) {
    tools_dir <- Sys.getenv("GWASPHERE_TOOLS_DIR", file.path(Sys.getenv("HOME"), "gwasphere_tools"))
    magma_bin <- file.path(tools_dir, "MAGMA", "magma")
    if (file.exists(magma_bin) && file.access(magma_bin, 1) == 0) {
      add("MAGMA", "MAGMA program", "ok", magma_bin)
    } else if (nzchar(Sys.which("magma"))) {
      add("MAGMA", "MAGMA program", "ok", Sys.which("magma"))
    } else {
      add("MAGMA", "MAGMA program", "error",
          paste("magma not found in", file.path(tools_dir, "MAGMA"), "or in PATH"))
    }
    for (f in list(list("Gene location file", p$gene_loc, "error"),
                   list("Gene-set file (MSigDB)", p$geneset, "warn"),
                   list("GTEx tissue file", p$gtex, "warn"))) {
      label <- f[[1]]; path <- f[[2]]; severity <- f[[3]]
      if (!has(path)) {
        add("MAGMA", label, severity, if (severity == "error") "Not set." else "Not set: this analysis will be skipped.")
      } else if (!file.exists(path) || file.size(path) == 0) {
        add("MAGMA", label, severity,
            paste0("Not found or empty: ", path, if (severity == "warn") " (this analysis will be skipped)" else ""))
      } else {
        add("MAGMA", label, "ok", path)
      }
    }
  }

  # ---- 5. Novelty / GWAS Catalog + PubMed ----------------------------------
  if (isTRUE(p$run_novelty)) {
    catalog_ok <- FALSE
    if (!has(p$catalog_tsv)) {
      add("Novelty / PubMed", "GWAS Catalog TSV", "error", "Not set.")
    } else if (!file.exists(p$catalog_tsv) || file.size(p$catalog_tsv) == 0) {
      add("Novelty / PubMed", "GWAS Catalog TSV", "error", paste("Not found or empty:", p$catalog_tsv))
    } else {
      header <- strsplit(readLines(p$catalog_tsv, n = 1, warn = FALSE), "\t")[[1]]
      need <- c("MAPPED_TRAIT", "MAPPED_TRAIT_URI")
      miss <- setdiff(need, header)
      if (length(miss) > 0) {
        add("Novelty / PubMed", "GWAS Catalog TSV", "error",
            paste("Not a GWAS Catalog associations file: missing column(s)", paste(miss, collapse = ", ")))
      } else {
        catalog_ok <- TRUE
        add("Novelty / PubMed", "GWAS Catalog TSV", "ok", p$catalog_tsv)
      }
    }

    if (has(p$trait_map_xlsx)) {
      map <- tryCatch(read_trait_map_dv(p$trait_map_xlsx), error = function(e) e)
      if (!file.exists(p$trait_map_xlsx)) {
        add("Novelty / PubMed", "Trait mapping file", "error", paste("Not found:", p$trait_map_xlsx))
      } else if (inherits(map, "error")) {
        add("Novelty / PubMed", "Trait mapping file", "error", paste("Cannot read:", conditionMessage(map)))
      } else {
        names(map) <- trimws(names(map))
        miss <- setdiff(c("trait", "EFO_ID"), names(map))
        if (length(miss) > 0) {
          add("Novelty / PubMed", "Trait mapping file", "error",
              paste0("Missing column(s): ", paste(miss, collapse = ", "),
                     ". Columns found: ", paste(names(map), collapse = ", "),
                     if (length(names(map)) == 1 && grepl(";", names(map))) " (separator ';'? use ',' or save as .xlsx)" else ""))
        } else {
          map$trait  <- trimws(map$trait)
          map$EFO_ID <- trimws(map$EFO_ID)
          add("Novelty / PubMed", "Trait mapping file", "ok",
              paste0(nrow(map), " trait(s): ", paste(head(map$trait, 10), collapse = ", ")))

          no_map <- setdiff(regenie_traits, map$trait)
          if (length(regenie_traits) > 0 && length(no_map) > 0)
            add("Novelty / PubMed", "Traits vs .regenie.gz", "warn",
                paste0("No row in the mapping file for: ", paste(no_map, collapse = ", "),
                       ". 'trait' must be the file name without .regenie.gz."))
          not_found <- setdiff(map$trait, regenie_traits)
          if (length(regenie_traits) > 0 && length(not_found) > 0)
            add("Novelty / PubMed", "Traits vs .regenie.gz", "warn",
                paste("Mapped trait(s) with no .regenie.gz file:", paste(not_found, collapse = ", ")))

          efo <- map$EFO_ID[!is.na(map$EFO_ID) & nzchar(map$EFO_ID)]
          bad_fmt <- efo[!grepl("^[A-Za-z]+_[A-Za-z0-9]+$", efo)]   # EFO_0004340, OBA_2040167, MONDO_0005148, ...
          if (length(bad_fmt) > 0)
            add("Novelty / PubMed", "EFO_ID", "error",
                paste("Invalid ID format (expected e.g. EFO_0004340):", paste(bad_fmt, collapse = ", ")))
          if (catalog_ok) {
            good <- setdiff(efo, bad_fmt)
            absent <- setdiff(good, strings_in_file(good, p$catalog_tsv))
            if (length(absent) > 0)
              add("Novelty / PubMed", "EFO_ID", "warn",
                  paste("Not found in the GWAS Catalog (novelty cannot be assessed, all loci will be 'novel'):",
                        paste(absent, collapse = ", ")))
            else if (length(good) > 0)
              add("Novelty / PubMed", "EFO_ID", "ok", "All EFO IDs found in the GWAS Catalog.")
          }
        }
      }
    } else if (has(p$default_trait_string)) {
      if (length(regenie_traits) > 1)
        add("Novelty / PubMed", "Trait string", "warn",
            paste0("The same trait string is used for all ", length(regenie_traits),
                   " traits: use a mapping file for multiple traits."))
      if (catalog_ok) {
        if (length(strings_in_file(p$default_trait_string, p$catalog_tsv, ignore_case = TRUE)) == 0)
          add("Novelty / PubMed", "Trait string", "warn",
              paste0("'", p$default_trait_string, "' does not occur in the GWAS Catalog: novelty cannot be ",
                     "assessed and all loci will be 'novel'. Use the trait name as written in the Catalog."))
        else
          add("Novelty / PubMed", "Trait string", "ok",
              paste0("'", p$default_trait_string, "' found in the GWAS Catalog."))
      }
    } else {
      add("Novelty / PubMed", "Trait", "warn",
          "Neither a trait string nor a mapping file: known/novel classification will be skipped.")
    }
  }

  do.call(rbind, checks)
}

# HTML report for the UI
validation_report_ui <- function(res) {
  icons  <- c(ok = "circle-check", warn = "triangle-exclamation", error = "circle-xmark")
  colors <- c(ok = "#155724", warn = "#856404", error = "#721c24")
  n_err  <- sum(res$status == "error"); n_warn <- sum(res$status == "warn")

  banner <- if (n_err > 0) {
    div(class = "alert alert-danger", style = "padding:8px 12px; margin:10px 0;",
        icon("circle-xmark"), strong(sprintf(" %d error(s)", n_err)),
        if (n_warn > 0) sprintf(", %d warning(s)", n_warn),
        ": the pipeline would fail. Fix the inputs marked in red.")
  } else if (n_warn > 0) {
    div(class = "alert alert-warning", style = "padding:8px 12px; margin:10px 0;",
        icon("triangle-exclamation"), strong(sprintf(" %d warning(s)", n_warn)),
        ": the pipeline can run, but check the points below.")
  } else {
    div(class = "alert alert-success", style = "padding:8px 12px; margin:10px 0;",
        icon("circle-check"), strong(" All inputs validated — ready to launch."))
  }

  rows <- lapply(seq_len(nrow(res)), function(i) {
    r <- res[i, ]
    tags$tr(
      tags$td(style = paste0("color:", colors[[r$status]], "; white-space:nowrap; vertical-align:top;"),
              icon(icons[[r$status]])),
      tags$td(style = "white-space:nowrap; vertical-align:top; padding-right:8px;",
              strong(r$section), br(), span(style = "color:#666;", r$item)),
      tags$td(style = paste0("word-break:break-all; color:", if (r$status == "ok") "#333" else colors[[r$status]], ";"),
              r$message)
    )
  })
  tagList(banner,
          tags$table(class = "table table-condensed", style = "font-size:12px; margin-bottom:0;",
                     tags$tbody(rows)))
}