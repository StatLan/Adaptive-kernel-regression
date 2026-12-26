# Run once from the repository root in a fresh R session.
archive <- file.path("vendor", "KRLS_1.7-1.tar.gz")
if (!file.exists(archive)) {
  stop("Start R in the project root.")
}
stopifnot(unname(tools::md5sum(archive)) == "a49853ab5a0506d73f7bd7dfdccd8f3c")
installed_version <- function(pkg) {
  tryCatch(as.character(packageVersion(pkg)), error = function(e) NA_character_)
}

# Keep the original and replication environments compatible.
if (
  "KRLS" %in%
    loadedNamespaces() &&
    package_version(getNamespaceVersion("KRLS")) != package_version("1.7-1")
) {
  stop("Restart R to unload KRLS, then rerun setup.R.")
}
v <- installed_version("KRLS")
if (is.na(v) || package_version(v) != package_version("1.7-1")) {
  install.packages(archive, repos = NULL, type = "source")
}

packages <- c("mgcv", "gss", "assist", "lokern", "ggplot2", "patchwork",
              "rmarkdown", "pdftools", "base64enc")
missing_packages <- packages[is.na(vapply(packages, installed_version, character(1)))]
if (length(missing_packages)) {
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
}
if (
  packageVersion("KRLS") != package_version("1.7-1") ||
    !all(vapply(c(packages, "KRLS"), requireNamespace, logical(1), quietly = TRUE))
) {
  stop("Check the package installation messages and run setup.R again.")
}
versions <- vapply(c(packages, "KRLS"), installed_version, character(1))
print(versions)
if (!versions["gss"] %in% c("2.2.8", "2.2.9") || !versions["mgcv"] %in% c("1.9.1", "1.9.3")) {
  message("For numerical replication, see the tested gss and mgcv versions in README.md.")
}
