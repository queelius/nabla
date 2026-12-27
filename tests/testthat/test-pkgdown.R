# Tests for pkgdown reference index configuration (_pkgdown.yml)

.parse_pkgdown_reference <- function(lines) {
  sections <- list()
  cur_title <- NULL
  in_ref <- FALSE
  in_contents <- FALSE

  for (line in lines) {
    if (grepl("^\\s*#|^\\s*$", line)) next
    if (grepl("^reference:\\s*$", line)) {
      in_ref <- TRUE
      next
    }
    if (in_ref && grepl("^[A-Za-z0-9_-]+:", line)) {
      break
    }
    if (!in_ref) next

    if (grepl("^\\s*-\\s*title:\\s*", line)) {
      cur_title <- trimws(sub("^\\s*-\\s*title:\\s*", "", line))
      cur_title <- sub("^['\"](.*)['\"]$", "\\1", cur_title)
      sections[[cur_title]] <- character(0)
      in_contents <- FALSE
    } else if (grepl("^\\s*contents:\\s*$", line)) {
      in_contents <- TRUE
    } else if (grepl("^\\s*(desc|subtitle):\\s*", line)) {
      in_contents <- FALSE
    } else if (in_contents && grepl("^\\s*-\\s+", line)) {
      topic <- trimws(sub("^\\s*-\\s+", "", line))
      topic <- sub("^['\"`](.*)['\"`]$", "\\1", topic)
      sections[[cur_title]] <- c(sections[[cur_title]], topic)
    }
  }

  sections
}

test_that("_pkgdown.yml covers all Rd topics in grouped reference sections", {
  pkg_root <- testthat::test_path("..", "..")
  skip_if_not(
    file.exists(file.path(pkg_root, "DESCRIPTION")) &&
      dir.exists(file.path(pkg_root, "man")),
    "Requires package source tree"
  )

  pkgdown_path <- file.path(pkg_root, "_pkgdown.yml")
  expect_true(file.exists(pkgdown_path))

  sections <- .parse_pkgdown_reference(readLines(pkgdown_path, warn = FALSE))
  expect_true(length(sections) >= 5L)

  expect_true(all(c(
    "Constructors",
    "Accessors",
    "Differentiation",
    "Higher-order",
    "Special functions"
  ) %in% names(sections)))

  expect_true(all(c("dual", "dual_variable", "dual_constant", "dual_vector") %in%
                    sections[["Constructors"]]))
  expect_true(all(c("value", "deriv", "is_dual") %in%
                    sections[["Accessors"]]))
  expect_true(all(c("D", "gradient", "hessian", "jacobian") %in%
                    sections[["Differentiation"]]))
  expect_true(all(c("dual_variable_n", "dual_constant_n", "deriv_n",
                    "differentiate_n") %in% sections[["Higher-order"]]))
  expect_true(all(c("erf", "erfc", "beta", "lbeta", "psigamma") %in%
                    sections[["Special functions"]]))

  rd_files <- list.files(file.path(pkg_root, "man"), pattern = "\\.Rd$",
                         full.names = TRUE)
  rd_names <- vapply(rd_files, function(f) {
    lines <- readLines(f, warn = FALSE)
    name_line <- grep("^\\\\name\\{", lines, value = TRUE)[1]
    sub("^\\\\name\\{([^}]+)\\}.*$", "\\1", name_line)
  }, character(1))
  names(rd_names) <- NULL

  listed <- unlist(sections, use.names = FALSE)
  expect_equal(anyDuplicated(listed), 0L)
  expect_setequal(listed, rd_names)
})
