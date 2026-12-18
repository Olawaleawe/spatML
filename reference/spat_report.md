# Automated analysis report

Writes an R Markdown report for a fitted `spat_ml` model, with
cross-validated performance, the integrated model audit
([`spat_audit`](https://olawaleawe.github.io/spatML/reference/spat_audit.md)),
optional fairness audit and explanations, and a reproducibility record,
and renders it to HTML (or Word/PDF) when rmarkdown and pandoc are
available.

## Usage

``` r
spat_report(
  object,
  file = file.path(tempdir(), "spatML-report.html"),
  title = "Spatial machine learning report",
  author = "spatML",
  explanation = NULL,
  fairness = NULL,
  format = c("html_document", "word_document", "pdf_document"),
  render = TRUE
)
```

## Arguments

- object:

  A `spat_ml` object.

- file:

  Output file. The R Markdown source and the saved objects are written
  next to it.

- title:

  Report title.

- author:

  Report author.

- explanation:

  Optional `spat_explain` object.

- fairness:

  Optional `spat_fairness` object.

- format:

  `"html_document"`, `"word_document"` or `"pdf_document"`.

- render:

  Logical; render the report. If `FALSE` (or rendering is not possible)
  only the R Markdown file is written.

## Value

The path of the rendered report (or of the R Markdown source),
invisibly.

## Examples

``` r
# \donttest{
m <- spat_ml(log(zinc) ~ elev + sqrt(dist), meuse_soil, "lm",
             validation = "block", seed = 1)
out <- spat_report(m, file = file.path(tempdir(), "zinc-report.html"),
                   render = FALSE)
# }
```
