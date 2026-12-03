# Source this file from any working directory. No packages are installed here.
if (.Platform$OS.type == "windows" &&
    any(Sys.getenv(c("LC_ALL", "LC_CTYPE", "LANG")) == "C.UTF-8") &&
    !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(try(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), silent = TRUE))
}
.proximal_loader_candidates <- vapply(sys.frames(), function(frame) {
  path <- frame$ofile
  if (is.character(path) && length(path) == 1L && !is.na(path)) path else ""
}, character(1))
.proximal_loader_candidates <- .proximal_loader_candidates[
  nzchar(.proximal_loader_candidates) &
    basename(.proximal_loader_candidates) == "load_all.R"]
if (length(.proximal_loader_candidates)) {
  .proximal_loader_file <- normalizePath(tail(.proximal_loader_candidates, 1L),
    winslash = "/", mustWork = TRUE)
} else {
  .proximal_loader_root_hint <- getOption("proximal_simulation.root", getwd())
  .proximal_loader_file <- normalizePath(file.path(.proximal_loader_root_hint, "load_all.R"),
    winslash = "/", mustWork = TRUE)
  rm(.proximal_loader_root_hint)
}
.proximal_loader_root <- dirname(.proximal_loader_file)
options(proximal_simulation.root = .proximal_loader_root)
for (.proximal_loader_module in c("dgp.R", "features.R", "minimax.R",
                                  "conventional.R", "diaz_hejazi.R",
                                  "estimation.R", "reporting.R", "simulation.R")) {
  source(file.path(.proximal_loader_root, "R", .proximal_loader_module), local = FALSE)
}
rm(.proximal_loader_file, .proximal_loader_root, .proximal_loader_module,
   .proximal_loader_candidates)
invisible(TRUE)
