# Import age-matched observations and reconstruct model predictors.
# The original workbook stores grip and outcome in columns 4 and 5.
sheet_names <- c(Absolute_SA = "Absolute grip strength_SA",
                 Absolute_DI = "Absolute grip strength_DI",
                 Relative_SA = "Relative grip strength_SA",
                 Relative_DI = "Relative grip strength_DI")
expected_n <- c(Absolute_SA = 38L, Absolute_DI = 37L,
                Relative_SA = 38L, Relative_DI = 37L)

prepare_data <- function(raw, name) {
  raw <- as.data.frame(raw)
  if (ncol(raw) < 5L || !setequal(names(raw)[1:3], c("Mouse ID", "Age (weeks)", "Sex"))) {
    stop(name, ": expected Mouse ID, Age (weeks), Sex in the first three columns, followed by grip and outcome.")
  }
  d <- data.frame(MouseID = factor(raw[["Mouse ID"]]),
                  Age = factor(raw[["Age (weeks)"]], levels = c(12, 16, 25, 37)),
                  Sex = factor(raw[["Sex"]], levels = c("Female", "Male")),
                  Grip = raw[[4]], Outcome = raw[[5]])
  if (!is.numeric(d$Grip) || !is.numeric(d$Outcome) || anyNA(d) ||
      any(!is.finite(d$Grip)) || any(!is.finite(d$Outcome)) || any(d$Grip <= 0)) {
    stop(name, ": missing, invalid or non-positive grip values; check paired input records.")
  }
  if (any(trimws(as.character(d$MouseID)) == "") || anyDuplicated(d[c("MouseID", "Age")])) stop(name, ": empty mouse ID or duplicate visit.")
  if (any(vapply(split(d$Sex, d$MouseID), function(x) length(unique(x)) != 1L, logical(1)))) stop(name, ": sex varies within mouse.")
  if (nrow(d) != expected_n[[name]] || nlevels(d$MouseID) != 10L ||
      length(unique(d$MouseID[d$Sex == "Male"])) != 5L ||
      length(unique(d$MouseID[d$Sex == "Female"])) != 5L) stop(name, ": unexpected study sample size.")
  if (grepl("_SA$", name) && any(d$Outcome < 0 | d$Outcome > 100)) stop(name, ": SA must be in percent, not percentage points of change.")
  if (grepl("_DI$", name) && any(abs(d$Outcome) > 1)) stop(name, ": DI outside [-1, 1].")
  d$Grip_mean <- ave(d$Grip, d$MouseID, FUN = mean)
  d$Grip_within <- d$Grip - d$Grip_mean
  log_grip <- log10(d$Grip)
  d$Log10_grip_within <- log_grip - ave(log_grip, d$MouseID, FUN = mean)
  male <- as.integer(d$Sex == "Male")
  d$Male_grip_within <- male * d$Grip_within
  d$Female_grip_within <- (1 - male) * d$Grip_within
  d$Male_log10_grip_within <- male * d$Log10_grip_within
  for (a in c(16, 25, 37)) d[[paste0("Male_", a, "wk")]] <- male * as.integer(d$Age == a)
  stopifnot(max(abs(tapply(d$Grip_within, d$MouseID, mean))) < 1e-8,
            max(abs(tapply(d$Log10_grip_within, d$MouseID, mean))) < 1e-8)
  # Keep original derived columns for an audit, not as the final predictors.
  derived <- c("Grip_within", "Log10_grip_within", "Male_grip_within", "Female_grip_within",
               "Male_log10_grip_within", "Male_16wk", "Male_25wk", "Male_37wk")
  for (v in intersect(derived, names(raw))) {
    if (!is.numeric(raw[[v]]) || any(!is.finite(raw[[v]]))) stop(name, ": invalid original derived column ", v)
    d[[paste0(v, "_imported")]] <- raw[[v]]
  }
  attr(d, "input_columns") <- names(raw)[4:5]
  d
}

import_data <- function(path) {
  available <- readxl::excel_sheets(path)
  if (!all(sheet_names %in% available)) stop("Missing worksheets: ", paste(setdiff(sheet_names, available), collapse = ", "))
  setNames(lapply(names(sheet_names), function(nm) {
    prepare_data(readxl::read_excel(path, sheet = sheet_names[[nm]]), nm)
  }), names(sheet_names))
}

audit_inputs <- function(datasets) {
  validation <- do.call(rbind, lapply(names(datasets), function(nm) {
    d <- datasets[[nm]]
    data.frame(Dataset = nm, Observations = nrow(d), Mice = nlevels(d$MouseID),
               Males = length(unique(d$MouseID[d$Sex == "Male"])),
               Females = length(unique(d$MouseID[d$Sex == "Female"])),
               Grip_column = attr(d, "input_columns")[1], Outcome_column = attr(d, "input_columns")[2])
  }))
  write_table(validation, "input_validation.csv")
  offsets <- do.call(rbind, lapply(names(datasets), function(nm) {
    d <- datasets[[nm]]
    imported <- grep("_imported$", names(d), value = TRUE)
    do.call(rbind, lapply(imported, function(v) {
      base <- sub("_imported$", "", v)
      do.call(rbind, lapply(split(d, d$MouseID), function(m) {
        delta <- m[[v]] - m[[base]]
        data.frame(Dataset = nm, MouseID = as.character(m$MouseID[1]), Variable = base,
                   Mean_offset = mean(delta), Min_offset = min(delta), Max_offset = max(delta),
                   Offset_range = diff(range(delta)))
      }))
    }))
  }))
  if (!is.null(offsets)) write_table(offsets, "imported_predictor_audit.csv")
  invisible(validation)
}

datasets <- import_data(input_file)
audit_inputs(datasets)
