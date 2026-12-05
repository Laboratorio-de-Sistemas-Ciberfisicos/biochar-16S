# src/99_environment.R
# Records the computing environment: R, Bioconductor and package versions, sessionInfo,
# and BibTeX citations of the packages actually used.
# Output: docs/package_versions.csv ; docs/sessionInfo.txt ; docs/packages.bib ;
#         validation/09_environment.txt

source(here::here("config", "config.R"))
source(here::here("src", "utils.R"))
start_validation(file.path(DIR$val, "09_environment.txt"))

BIOC <- c("dada2", "phyloseq", "Biostrings", "ShortRead")
CRAN <- c("vegan", "ggplot2", "gplots", "here", "digest", "pbapply", "BiocManager")

step("Package versions", {
  pk <- c(BIOC, CRAN)
  v  <- data.frame(package = pk,
                   version = sapply(pk, function(p) as.character(packageVersion(p))),
                   source  = ifelse(pk %in% BIOC, "Bioconductor", "CRAN"), row.names = NULL)
  write.csv(v, file.path(DIR$docs, "package_versions.csv"), row.names = FALSE)
  log_print(v)
  log_line(R.version.string, " | Bioconductor ", as.character(BiocManager::version()))
  writeLines(capture.output(sessionInfo()), file.path(DIR$docs, "sessionInfo.txt"))
  check("all packages report a version", sum(is.na(v$version)), "0", !anyNA(v$version))
})

step("Citations", {
  bib <- c(as.character(toBibtex(citation())),
           unlist(lapply(c(BIOC, c("vegan", "ggplot2", "gplots")), function(p)
             as.character(toBibtex(citation(p))))))
  writeLines(bib, file.path(DIR$docs, "packages.bib"))
  check("packages.bib written", file.exists(file.path(DIR$docs, "packages.bib")), "TRUE",
        file.exists(file.path(DIR$docs, "packages.bib")))
})

end_validation()