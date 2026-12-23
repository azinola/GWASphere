# =============================================================================
# modules/last_run.R
#
# Remembers the parameters of the last launched analysis, so that a new
# session of the app pre-fills the forms instead of starting from scratch.
#
# Parameters are written to a small hidden JSON file per form, on the cluster
# filesystem (not in the browser), so they survive closing the app, a new
# SSH tunnel on a different port, or a different browser:
#   <launch dir>/.gwasphere_last_run_<name>.json
#
# <launch dir> is the folder run.sh was launched from (exported by run.sh as
# GWASPHERE_STATE_DIR). Fallbacks: SLURM_SUBMIT_DIR, then the R working dir
# at startup.
# =============================================================================

.GWASPHERE_STATE_DIR <- local({
  d <- Sys.getenv("GWASPHERE_STATE_DIR")
  if (!nzchar(d)) d <- Sys.getenv("SLURM_SUBMIT_DIR")
  if (!nzchar(d)) d <- getwd()
  d
})

.last_run_dir <- function() .GWASPHERE_STATE_DIR

.last_run_file <- function(name) {
  file.path(.last_run_dir(), paste0(".gwasphere_last_run_", name, ".json"))
}

# Collect the current value of every input listed in `types` (names = input IDs)
collect_inputs <- function(input, types) {
  ids <- names(types)
  setNames(lapply(ids, function(id) input[[id]]), ids)
}

# Save a named list of values. Never fails: a problem here must not block a launch.
save_last_run <- function(name, values) {
  tryCatch({
    dir.create(.last_run_dir(), recursive = TRUE, showWarnings = FALSE)
    values[["_saved_at"]] <- format(Sys.time(), "%Y-%m-%d %H:%M")
    f <- .last_run_file(name)
    jsonlite::write_json(values, f, auto_unbox = TRUE, pretty = TRUE, null = "null")
    # Readable/writable by the owner only, even if the launch folder is shared
    Sys.chmod(f, mode = "0600", use_umask = FALSE)
  }, error = function(e) {
    message("[last_run] Could not save parameters for '", name, "': ", e$message)
  })
  invisible(NULL)
}

# Load the saved values, or NULL if there is no previous run (or the file is broken)
load_last_run <- function(name) {
  f <- .last_run_file(name)
  if (!file.exists(f)) return(NULL)
  tryCatch(
    jsonlite::read_json(f, simplifyVector = TRUE),
    error = function(e) {
      message("[last_run] Could not read ", f, ": ", e$message)
      NULL
    }
  )
}

# Push saved values back into the UI.
# `types` maps input ID -> widget type:
#   "text", "numeric", "select", "radio", "checkbox", "buttons" (shinyWidgets::checkboxGroupButtons)
restore_inputs <- function(session, values, types) {
  if (is.null(values)) return(invisible(FALSE))
  for (id in names(types)) {
    v <- values[[id]]
    if (is.null(v) || length(v) == 0) next
    switch(types[[id]],
      text     = updateTextInput(session, id, value = as.character(v)),
      numeric  = updateNumericInput(session, id, value = v),
      select   = updateSelectInput(session, id, selected = v),
      radio    = updateRadioButtons(session, id, selected = v),
      checkbox = updateCheckboxInput(session, id, value = isTRUE(v)),
      buttons  = shinyWidgets::updateCheckboxGroupButtons(session, id, selected = unlist(v))
    )
  }
  showNotification(
    paste0("Parameters loaded from your last run",
           if (!is.null(values[["_saved_at"]])) paste0(" (", values[["_saved_at"]], ")"),
           "."),
    type = "message", duration = 6, session = session
  )
  invisible(TRUE)
}