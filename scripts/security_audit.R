# ==============================================================================
# scripts/security_audit.R
#
# Automated pre-commit privacy, credential, and file-hygiene audit for UiB_PROLONG.
# Scans all files in the repository working tree (excluding .git/) and fails
# with exit status 1 if any prohibited data extension, oversized file, local/HPC
# path, server credential pattern, or participant identifier is detected.
# ==============================================================================

repo_candidates <- c(".", "..")
repo_root <- normalizePath(
  repo_candidates[file.exists(file.path(repo_candidates, "config", "config.R"))][1],
  winslash = "/", mustWork = TRUE
)

all_files <- list.files(repo_root, recursive = TRUE, full.names = TRUE, all.files = TRUE, no.. = TRUE)
all_files <- all_files[!grepl("(^|/)(?:\\.git|__pycache__)(/|$)", gsub("\\\\", "/", all_files))]
all_files <- all_files[file.info(all_files)$isdir == FALSE]

rel_paths <- substring(gsub("\\\\", "/", all_files), nchar(repo_root) + 2L)

violations <- character(0)

# 1. Prohibited data, binary, or secret file extensions
forbidden_ext_regex <- "\\.(csv|tsv|txt|xlsx|xls|rds|rdata|rda|parquet|vcf|gz|tbi|bed|bim|fam|glm|clumped|out|raw|env|pem|key|ppk|pdf|png)$"
bad_ext <- rel_paths[grepl(forbidden_ext_regex, tolower(rel_paths))]
if (length(bad_ext) > 0) {
  violations <- c(violations, paste("Prohibited data/binary file:", bad_ext))
}

# 2. File size cap (250 KB max per source/doc file)
sizes_kb <- file.info(all_files)$size / 1024
oversized <- rel_paths[sizes_kb > 250]
if (length(oversized) > 0) {
  violations <- c(violations, sprintf("Oversized file (>250 KB): %s", oversized))
}

# 3. Content regex audit (skipping this audit script itself to avoid self-matching patterns)
sensitive_patterns <- list(
  Personal_Local_Path = list(rx = "(Users[/\\\\]TXT|/home/txt|OneDrive - University of Bergen|to Tung)", ic = TRUE),
  Internal_HPC_Path   = list(rx = "(/ludc/|Active_Projects|Brown_server)", ic = TRUE),
  Credentials_Keys    = list(rx = "(sshpass|password\\s*=|passwd\\s*=|api_key\\s*=\\s*['\"][A-Za-z0-9_\\-]{10,}|BEGIN (RSA|OPENSSH|PRIVATE) KEY)", ic = TRUE),
  IPv4_Address        = list(rx = "\\b([0-9]{1,3}\\.){3}[0-9]{1,3}\\b", ic = FALSE),
  Cohort_Subject_ID   = list(rx = "\\b(SDCC[-_][0-9]{2,}|SWE[-_][0-9]{2,}|DNK[-_][0-9]{2,})\\b", ic = TRUE)
)

for (idx in seq_along(all_files)) {
  rp <- rel_paths[idx]
  if (rp == "scripts/security_audit.R") next
  lines <- readLines(all_files[idx], warn = FALSE, encoding = "UTF-8")
  for (pat_name in names(sensitive_patterns)) {
    spec <- sensitive_patterns[[pat_name]]
    hits <- grep(spec$rx, lines, ignore.case = spec$ic, perl = TRUE)
    if (length(hits) > 0) {
      violations <- c(
        violations,
        sprintf("[%s] %s (lines: %s)", pat_name, rp, paste(head(hits, 5), collapse = ","))
      )
    }
  }
}

if (length(violations) > 0) {
  cat("SECURITY AUDIT FAILED — Violations detected:\n")
  for (v in violations) cat("  - ", v, "\n", sep = "")
  quit(save = "no", status = 1L)
} else {
  cat(sprintf("SECURITY AUDIT PASSED: %d tracked/working files verified clean (0 data files, 0 secrets, 0 PII/server paths).\n",
              length(all_files)))
}
