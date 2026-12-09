
# Scan for the legacy tokens (something like CER/YMH/HYS) and convert them in a way so that these strings behave as one genotypes.
# these converted strigns will be trated as founders until more info availabel on their origin.


normalize_ws_token <- function(x) {
  x <- as.character(x)
  if (length(x) == 0) return(x)
  na_idx <- is.na(x)
  x[!na_idx] <- trimws(x[!na_idx])
  x[!na_idx] <- gsub("\\s+", " ", x[!na_idx])
  x
}

# find such tokens in a vector of pedigree strings.  Returns a character vector of the found tokens.

find_slash_only_tokens <- function(pedigree_strings,
                                   min_segments = 3,
                                   segment_regex = "[A-Za-z]{2,10}") {
  pedigree_strings <- normalize_ws_token(pedigree_strings)

  # Build a regex like:  SEG(/SEG){min_segments-1,}
  # Example min_segments=3:  [A-Za-z]{2,10}(?:/[A-Za-z]{2,10}){2,}
  reps <- min_segments - 1
  pat <- paste0("(?<!/)\\b", segment_regex, "(?:/", segment_regex, "){", reps, ",}\\b(?!/)")
  # (?<!/) and (?!/) help avoid capturing across '//' accidentally

  out <- character()
  for (s in pedigree_strings) {
    if (is.na(s) || s == "") next
    # Quickly skip if no slash
    if (!grepl("/", s, fixed = TRUE)) next
    m <- gregexpr(pat, s, perl = TRUE)
    hits <- regmatches(s, m)[[1]]
    if (length(hits) > 0) out <- c(out, hits)
  }
  out
}

# Build a token report with counts and examples ..........................................
build_token_report <- function(df,
                               pedigree_col = "Pedigree",
                               line_col = "Line",
                               min_segments = 3,
                               segment_regex = "[A-Za-z]{2,10}",
                               max_example_lines = 8) {

  stopifnot(all(c(pedigree_col, line_col) %in% names(df)))

  tokens <- find_slash_only_tokens(df[[pedigree_col]],
                                  min_segments = min_segments,
                                  segment_regex = segment_regex)

  if (length(tokens) == 0) {
    return(data.frame(token = character(),
                      n = integer(),
                      example_lines = character(),
                      stringsAsFactors = FALSE))
  }

  tab <- sort(table(tokens), decreasing = TRUE)
  token_list <- names(tab)

  example_lines <- vapply(token_list, function(tok) {
    # Which rows contain this token as a substring?
    idx <- which(grepl(tok, df[[pedigree_col]], fixed = TRUE))
    ex <- unique(df[[line_col]][idx])
    ex <- ex[!is.na(ex)]
    paste(utils::head(ex, max_example_lines), collapse = "; ")
  }, character(1))

  data.frame(token = token_list,
             n = as.integer(tab),
             example_lines = example_lines,
             stringsAsFactors = FALSE)
}

write_token_report <- function(df,
                               out_csv = "legacy_slash_tokens_report.csv",
                               ...) {
  rep <- build_token_report(df, ...)
  utils::write.csv(rep, out_csv, row.names = FALSE, quote = TRUE)
  rep
}

#  atomization........................................................
# for selected tokens, replace internal "/" with "_".
# Example: "CER/YMH/HYS" -> "CER_YMH_HYS"

atomize_tokens <- function(pedigree_strings, tokens_to_atomize) {
  pedigree_strings <- as.character(pedigree_strings)
  tokens_to_atomize <- unique(tokens_to_atomize[!is.na(tokens_to_atomize) & tokens_to_atomize != ""])

  if (length(tokens_to_atomize) == 0) return(pedigree_strings)

  # Replace longer tokens first (avoids partial overlaps)
  tokens_to_atomize <- tokens_to_atomize[order(nchar(tokens_to_atomize), decreasing = TRUE)]

  for (tok in tokens_to_atomize) {
    replacement <- gsub("/", "_", tok, fixed = TRUE)
    pedigree_strings <- gsub(tok, replacement, pedigree_strings, fixed = TRUE)
  }
  pedigree_strings
}

# Convenience wrapper for the input df
atomize_df_pedigrees <- function(df,
                                 tokens_to_atomize,
                                 pedigree_col = "Pedigree") {
  stopifnot(pedigree_col %in% names(df))
  df[[pedigree_col]] <- atomize_tokens(df[[pedigree_col]], tokens_to_atomize)
  df
}

#### Script ends here !
