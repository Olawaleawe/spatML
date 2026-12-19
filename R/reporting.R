#' Reproducibility record
#'
#' Captures the information needed to reproduce an analysis: software
#' versions, platform, date, and for a \code{spat_ml} object its call,
#' seed and validation design.
#'
#' @param object Optional \code{spat_ml} object.
#' @return An object of class \code{spat_reproducibility} (a list).
#' @examples
#' spat_reproducibility()
#' @export
spat_reproducibility <- function(object = NULL) {
  pk <- c("spatML", "sf", "ggplot2", "ranger", "xgboost", "gbm", "glmnet", "e1071",
          "nnet", "mgcv", "randomForest", "rpart")
  ver <- vapply(pk, function(p) {
    if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p))
    else NA_character_
  }, character(1))
  out <- list(date = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
              r_version = R.version.string, platform = R.version$platform,
              packages = ver[!is.na(ver)])
  if (inherits(object, "spat_ml")) {
    out$call <- gsub("\\s+", " ", paste(deparse(object$call), collapse = " "))
    out$seed <- object$seed
    out$validation <- sprintf("%s (%d folds, buffer %s)", object$validation,
                              object$k, object$buffer)
  }
  class(out) <- "spat_reproducibility"
  out
}

#' @export
print.spat_reproducibility <- function(x, ...) {
  cat("<spatML reproducibility record>\n")
  cat(sprintf("  Date      : %s\n", x$date))
  cat(sprintf("  R         : %s\n", x$r_version))
  cat(sprintf("  Platform  : %s\n", x$platform))
  cat(sprintf("  Packages  : %s\n",
              paste(sprintf("%s %s", names(x$packages), x$packages), collapse = ", ")))
  if (!is.null(x$call)) {
    cat(sprintf("  Call      : %s\n", x$call))
    cat(sprintf("  Seed      : %s\n", if (is.null(x$seed)) "not set" else x$seed))
    cat(sprintf("  Validation: %s\n", x$validation))
  }
  invisible(x)
}

#' Automated analysis report
#'
#' Writes an R Markdown report for a fitted \code{spat_ml} model, with
#' cross-validated performance, the integrated model audit
#' (\code{\link{spat_audit}}), optional fairness audit and explanations, and a reproducibility record, and
#' renders it to HTML (or Word/PDF) when \pkg{rmarkdown} and pandoc are
#' available.
#'
#' @param object A \code{spat_ml} object.
#' @param file Output file. The R Markdown source and the saved objects are
#'   written next to it.
#' @param title Report title.
#' @param author Report author.
#' @param explanation Optional \code{spat_explain} object.
#' @param fairness Optional \code{spat_fairness} object.
#' @param format \code{"html_document"}, \code{"word_document"} or
#'   \code{"pdf_document"}.
#' @param render Logical; render the report. If \code{FALSE} (or rendering
#'   is not possible) only the R Markdown file is written.
#' @return The path of the rendered report (or of the R Markdown source),
#'   invisibly.
#' @examples
#' \donttest{
#' m <- spat_ml(log(zinc) ~ elev + sqrt(dist), meuse_soil, "lm",
#'              validation = "block", seed = 1)
#' out <- spat_report(m, file = file.path(tempdir(), "zinc-report.html"),
#'                    render = FALSE)
#' }
#' @export
spat_report <- function(object, file = file.path(tempdir(), "spatML-report.html"),
                        title = "Spatial machine learning report",
                        author = "spatML", explanation = NULL, fairness = NULL,
                        format = c("html_document", "word_document", "pdf_document"),
                        render = TRUE) {
  format <- match.arg(format)
  if (!inherits(object, "spat_ml")) stop("'object' must be a 'spat_ml'.", call. = FALSE)
  dir <- dirname(normalizePath(file, mustWork = FALSE))
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  stem <- tools::file_path_sans_ext(basename(file))
  rds <- file.path(dir, paste0(stem, "-objects.rds"))
  saveRDS(list(model = object, explanation = explanation, fairness = fairness), rds)
  rmd <- file.path(dir, paste0(stem, ".Rmd"))
  lines <- c(
    "---",
    sprintf("title: \"%s\"", gsub("\"", "'", title)),
    sprintf("author: \"%s\"", gsub("\"", "'", author)),
    sprintf("date: \"%s\"", format(Sys.Date())),
    sprintf("output: %s", format),
    "---", "",
    "```{r setup, include = FALSE}",
    "knitr::opts_chunk$set(echo = FALSE, message = FALSE, warning = FALSE, fig.width = 7, fig.height = 4.5)",
    "library(spatML)",
    sprintf("obj <- readRDS(\"%s\")", gsub("\\\\", "/", rds)),
    "m <- obj$model",
    "```", "",
    "## Model specification", "",
    "```{r}", "print(m)", "```", "",
    "## Cross-validated performance", "",
    "```{r}",
    "knitr::kable(data.frame(metric = names(m$metrics), value = round(m$metrics, 4)), row.names = FALSE)",
    "if (!is.null(m$fold_metrics)) knitr::kable(m$fold_metrics, digits = 4, row.names = FALSE, caption = 'Per-fold metrics')",
    "plot(m)", "```", "",
    "## Integrated model audit", "",
    "```{r}",
    "au <- spat_audit(m, nsim = 199, seed = 1)",
    "knitr::kable(au$scorecard, row.names = FALSE)",
    "if (inherits(m$data, 'sf')) plot(au$diagnostics)", "```", "")
  if (!is.null(fairness)) {
    lines <- c(lines, "## Geographic fairness audit", "", "```{r}",
               "print(obj$fairness)", "plot(obj$fairness)", "```", "")
  }
  if (!is.null(explanation)) {
    lines <- c(lines, "## Explainability", "", "```{r}",
               "s <- summary(obj$explanation)",
               "knitr::kable(as.data.frame(unclass(s)), digits = 4, row.names = FALSE)",
               "plot(obj$explanation)",
               "if (!is.null(obj$explanation$geometry)) spat_xai_map(obj$explanation, head(s$feature, 2))",
               "```", "")
  }
  lines <- c(lines, "## Reproducibility", "", "```{r}",
             "print(spat_reproducibility(m))", "```")
  writeLines(lines, rmd)
  can <- render && requireNamespace("rmarkdown", quietly = TRUE) &&
    rmarkdown::pandoc_available()
  if (!can) {
    if (render) message("rmarkdown/pandoc not available; wrote ", rmd)
    return(invisible(rmd))
  }
  out <- rmarkdown::render(rmd, output_file = basename(file), output_dir = dir,
                           quiet = TRUE, envir = new.env())
  invisible(out)
}
