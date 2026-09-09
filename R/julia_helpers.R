.rga_julia_state <- new.env(parent = emptyenv())
.rga_julia_state$circuitscape_key <- NA_character_

.rga_env_snapshot <- function(name) {
  Sys.getenv(name, unset = NA_character_)
}

.rga_restore_envvar <- function(name, value) {
  if (length(value) != 1L || is.na(value)) {
    Sys.unsetenv(name)
  } else {
    args <- list(value)
    names(args) <- name
    do.call(Sys.setenv, args)
  }

  invisible(value)
}

.rga_set_julia_bindir <- function(JULIA_HOME) {
  if (!dir.exists(JULIA_HOME)) {
    stop(
      "`JULIA_HOME` does not exist: ", JULIA_HOME, "\n",
      "Provide the path to the Julia `bin` directory, or leave `JULIA_HOME = NULL` ",
      "when JuliaConnectoR is already configured.",
      call. = FALSE
    )
  }

  julia_bindir <- normalizePath(JULIA_HOME, winslash = "/", mustWork = TRUE)
  Sys.setenv(JULIA_BINDIR = julia_bindir)
  julia_bindir
}

.rga_ensure_circuitscape <- function(context = "loading Circuitscape.jl") {
  key <- Sys.getenv("JULIA_BINDIR", unset = "")
  if (identical(.rga_julia_state$circuitscape_key, key)) {
    return(invisible(TRUE))
  }

  tryCatch(
    {
      JuliaConnectoR::juliaEval("using Circuitscape")
      .rga_julia_state$circuitscape_key <- key
      invisible(TRUE)
    },
    error = function(e) {
      stop(
        "Unable to load Circuitscape.jl through JuliaConnectoR while ",
        context, ".\n",
        "Check that Julia is available, `JULIA_HOME` points to the Julia `bin` ",
        "directory when supplied, and Circuitscape.jl is installed in that ",
        "Julia environment.\n",
        "JuliaConnectoR reported: ", conditionMessage(e),
        call. = FALSE
      )
    }
  )
}
