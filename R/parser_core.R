#  Main parsing scirpt for parsing pedigrees in wheat at OSU

# 1) String utilities ...........................................

# to normalize whitespaces
normalize_ws <- function(x) {
  if (is.na(x)) return(NA_character_)
  x <- trimws(x)
  x <- gsub("\\s+", " ", x)
  x
}

clean_parent_id <- function(x, strip_trailing_punct = TRUE) {
  # Conservative cleanup: remove trailing commas/semicolons introduced by spreadsheets.
  x <- normalize_ws(x)
  if (is.na(x) || x == "") return(x)
  if (strip_trailing_punct) {
    x <- gsub("[,;]+$", "", x)
    x <- trimws(x)
  }
  x
}


###### 2) Pedigree state object (stores nodes + counter)...........


new_ped_state <- function() {
  st <- new.env(parent = emptyenv())

  # ped is a map from ID -> list(p1=<female>, p2=<male>, internal=TRUE/FALSE)
  st$ped <- new.env(parent = emptyenv())

  # Internal node counter for X000001, X000002, ...
  st$x_counter <- 0L
  st
}

is_internal_x <- function(id) grepl("^X\\d{6}$", id)

new_x_id <- function(st) {
  st$x_counter <- st$x_counter + 1L
  sprintf("X%06d", st$x_counter)
}

set_parents <- function(st, id, p1, p2, internal = FALSE, overwrite = FALSE) {
  stopifnot(!is.na(id), id != "")
  if (!overwrite && exists(id, envir = st$ped, inherits = FALSE)) return(invisible(FALSE))
  assign(id, list(p1 = p1, p2 = p2, internal = internal), envir = st$ped)
  invisible(TRUE)
}

get_parents <- function(st, id) {
  if (!exists(id, envir = st$ped, inherits = FALSE)) return(NULL)
  get(id, envir = st$ped, inherits = FALSE)
}

ensure_founder <- function(st, id, strip_trailing_punct = TRUE) {
  # Ensure a real ID exists in the pedigree table. If unseen, register as founder (0,0).
  id <- clean_parent_id(id, strip_trailing_punct = strip_trailing_punct)
  if (is.na(id) || id == "" || id == "0") return(invisible(TRUE))
  if (!exists(id, envir = st$ped, inherits = FALSE)) {
    set_parents(st, id, "0", "0", internal = FALSE, overwrite = FALSE)
  }
  invisible(TRUE)
}

add_cross_node <- function(st, p1, p2, strip_trailing_punct = TRUE) {
  # Create an internal node X###### representing p1 (female) × p2 (male).
  if (!is_internal_x(p1)) ensure_founder(st, p1, strip_trailing_punct = strip_trailing_punct)
  if (!is_internal_x(p2)) ensure_founder(st, p2, strip_trailing_punct = strip_trailing_punct)
  xid <- new_x_id(st)
  set_parents(st, xid, p1, p2, internal = TRUE, overwrite = TRUE)
  xid
}


# 3) Backcross token interpretation .............................................


# Recognize and parse recurrent/backcross tokens.
# Returns either NULL or a list(base=<recurrent>, bc_times=<int>).
parse_recurrent_token <- function(tok,
                                  nstar_mode = c("use_count", "bc_times"),
                                  strip_trailing_punct = TRUE) {
  nstar_mode <- match.arg(nstar_mode)
  tok <- normalize_ws(tok)
  if (is.na(tok) || tok == "") return(NULL)

  # Prefix: "*2 Tubbs" or "*2Tubbs"
  if (grepl("^\\*\\d+", tok)) {
    k <- as.integer(sub("^\\*(\\d+).*$", "\\1", tok))
    base <- sub("^\\*\\d+\\s*", "", tok)
    base <- clean_parent_id(base, strip_trailing_punct = strip_trailing_punct)
    return(list(base = base, bc_times = k))
  }

  # Suffix: "HN4*2"
  if (grepl("\\*\\d+$", tok)) {
    k <- as.integer(sub("^.*\\*(\\d+)$", "\\1", tok))
    base <- sub("\\*\\d+$", "", tok)
    base <- clean_parent_id(base, strip_trailing_punct = strip_trailing_punct)
    return(list(base = base, bc_times = k))
  }

  # Count-style: "3*Weatherford"
  if (grepl("^\\d+\\*.+", tok)) {
    k <- as.integer(sub("^(\\d+)\\*.*$", "\\1", tok))
    base <- sub("^\\d+\\*", "", tok)
    base <- clean_parent_id(base, strip_trailing_punct = strip_trailing_punct)
    bc <- if (nstar_mode == "use_count") max(k - 1L, 0L) else k
    return(list(base = base, bc_times = bc))
  }

  NULL
}

expand_backcross <- function(st, recurrent_id, donor_id, bc_times,
                             strip_trailing_punct = TRUE) {
  # Expansion:
  #   node = recurrent × donor   (F1)
  #   repeat bc_times: node = recurrent × node
  node <- add_cross_node(st, recurrent_id, donor_id, strip_trailing_punct = strip_trailing_punct)
  if (bc_times > 0L) {
    for (k in seq_len(bc_times)) {
      node <- add_cross_node(st, recurrent_id, node, strip_trailing_punct = strip_trailing_punct)
    }
  }
  node
}

# 4) Top-level scanning helpers (braces + /n/ cross numbers)

find_matching_brace <- function(s, i_open) {
  # Find matching '}' for the '{' at i_open; supports nested braces.
  n <- nchar(s)
  stopifnot(substr(s, i_open, i_open) == "{")
  depth <- 1L
  i <- i_open + 1L
  while (i <= n && depth > 0L) {
    ch <- substr(s, i, i)
    if (ch == "{") depth <- depth + 1L
    if (ch == "}") depth <- depth - 1L
    i <- i + 1L
  }
  if (depth != 0L) stop("Unbalanced braces in: ", s)
  i - 1L
}

find_top_level_crossnums <- function(s) {
  # Detect /n/ occurrences at brace-depth 0 only.
  # Returns data.frame(value, start, end) where start/end are character indices.
  s <- normalize_ws(s)
  if (is.na(s) || s == "") return(data.frame(value=integer(), start=integer(), end=integer()))

  n <- nchar(s)
  depth <- 0L
  out_val <- integer(); out_s <- integer(); out_e <- integer()

  i <- 1L
  while (i <= n) {
    ch <- substr(s, i, i)
    if (ch == "{") { depth <- depth + 1L; i <- i + 1L; next }
    if (ch == "}") { depth <- depth - 1L; i <- i + 1L; next }

    if (depth == 0L && ch == "/") {
      # attempt match /digits/
      j <- i + 1L
      if (j <= n && grepl("[0-9]", substr(s, j, j))) {
        while (j <= n && grepl("[0-9]", substr(s, j, j))) j <- j + 1L
        if (j <= n && substr(s, j, j) == "/") {
          val <- as.integer(substr(s, i + 1L, j - 1L))
          out_val <- c(out_val, val)
          out_s <- c(out_s, i)
          out_e <- c(out_e, j)
          i <- j + 1L
          next
        }
      }
    }
    i <- i + 1L
  }

  data.frame(value = out_val, start = out_s, end = out_e)
}

split_at_span <- function(s, start, end) {
  # Split string s into left and right by removing substring [start,end] (inclusive).
  n <- nchar(s)
  left  <- if (start > 1L) substr(s, 1L, start - 1L) else ""
  right <- if (end < n)    substr(s, end + 1L, n)    else ""
  list(left = normalize_ws(left), right = normalize_ws(right))
}

split_top_level <- function(s, sep) {
  # Split by sep ("/" or "//") at brace-depth 0 only.
  s <- normalize_ws(s)
  if (is.na(s) || s == "") return(character())

  n <- nchar(s)
  depth <- 0L
  parts <- character()
  buf <- ""

  i <- 1L
  seplen <- nchar(sep)

  flush <- function() {
    parts <<- c(parts, normalize_ws(buf))
    buf <<- ""
  }

  while (i <= n) {
    ch <- substr(s, i, i)

    if (ch == "{") { depth <- depth + 1L; buf <- paste0(buf, ch); i <- i + 1L; next }
    if (ch == "}") { depth <- depth - 1L; buf <- paste0(buf, ch); i <- i + 1L; next }

    if (depth == 0L && i + seplen - 1L <= n &&
        substr(s, i, i + seplen - 1L) == sep) {
      flush()
      i <- i + seplen
      next
    }

    buf <- paste0(buf, ch)
    i <- i + 1L
  }

  flush()
  parts[nzchar(parts)]
}


##### 5) Parsing core  .............................................

# We represent "factors" as either:
#   - character: a node/parent ID (e.g. "Tubbs" or "X000123")
#   - list(kind="recurrent", base=<ID/node>, bc_times=<int>)
factor_is_recurrent <- function(x) is.list(x) && identical(x$kind, "recurrent")

parse_factor <- function(st, s,
                         nstar_mode = c("use_count","bc_times"),
                         strip_trailing_punct = TRUE) {
  nstar_mode <- match.arg(nstar_mode)
  s <- normalize_ws(s)
  if (is.na(s) || s == "") return("0")

  # If factor begins with a brace group "{...}" possibly followed by "*n"
  if (substr(s, 1L, 1L) == "{") {
    j <- find_matching_brace(s, 1L)
    inner <- substr(s, 2L, j - 1L)
    suffix <- substr(s, j + 1L, nchar(s))
    suffix <- normalize_ws(suffix)

    # Parse inside braces recursively to a node
    base_node <- parse_pedigree(st, inner,
                                nstar_mode = nstar_mode,
                                strip_trailing_punct = strip_trailing_punct)

    # Optional suffix backcross "*n" after the brace group: "{...}*2"
    if (!is.na(suffix) && nzchar(suffix) && grepl("^\\*\\d+$", suffix)) {
      bc <- as.integer(sub("^\\*(\\d+)$", "\\1", suffix))
      return(list(kind="recurrent", base=base_node, bc_times=bc))
    }

    return(base_node)
  }

  # Otherwise, it may be a backcross/recurrent token
  rec <- parse_recurrent_token(s, nstar_mode = nstar_mode,
                               strip_trailing_punct = strip_trailing_punct)
  if (!is.null(rec)) {
    return(list(kind="recurrent", base=rec$base, bc_times=rec$bc_times))
  }

  clean_parent_id(s, strip_trailing_punct = strip_trailing_punct)
}

cross_two <- function(st, left, right,
                      nstar_mode = c("use_count","bc_times"),
                      strip_trailing_punct = TRUE) {
  nstar_mode <- match.arg(nstar_mode)

  # Disallow ambiguous "recurrent vs recurrent"
  if (factor_is_recurrent(left) && factor_is_recurrent(right)) {
    stop("Ambiguous: recurrent/backcross tokens on BOTH sides of a cross.")
  }

  # If LEFT is recurrent: recurrent × donor
  if (factor_is_recurrent(left)) {
    recurrent <- left$base
    donor <- right
    if (!is_internal_x(recurrent)) ensure_founder(st, recurrent, strip_trailing_punct = strip_trailing_punct)
    if (!is_internal_x(donor)) ensure_founder(st, donor, strip_trailing_punct = strip_trailing_punct)
    return(expand_backcross(st, recurrent, donor, left$bc_times, strip_trailing_punct = strip_trailing_punct))
  }

  # If RIGHT is recurrent: recurrent × donor (recurrent on right means right is recurrent)
  if (factor_is_recurrent(right)) {
    recurrent <- right$base
    donor <- left
    if (!is_internal_x(recurrent)) ensure_founder(st, recurrent, strip_trailing_punct = strip_trailing_punct)
    if (!is_internal_x(donor)) ensure_founder(st, donor, strip_trailing_punct = strip_trailing_punct)
    return(expand_backcross(st, recurrent, donor, right$bc_times, strip_trailing_punct = strip_trailing_punct))
  }

  # Normal cross: left (female) × right (male)
  add_cross_node(st, left, right, strip_trailing_punct = strip_trailing_punct)
}

parse_no_crossnums <- function(st, s,
                              nstar_mode = c("use_count","bc_times"),
                              strip_trailing_punct = TRUE) {
  # No /n/ present at top level. Use precedence: '/' higher than '//'.
  nstar_mode <- match.arg(nstar_mode)
  s <- normalize_ws(s)
  if (is.na(s) || s == "") return("0")

  # First split by '//' (lowest precedence); fold left-associative across those parts.
  double_parts <- split_top_level(s, "//")
  node <- NULL

  for (i in seq_along(double_parts)) {
    part <- double_parts[i]

    # Within each part, split by '/' (higher precedence) and fold left-associative.
    single_parts <- split_top_level(part, "/")
    seq_node <- NULL

    for (j in seq_along(single_parts)) {
      f <- parse_factor(st, single_parts[j],
                        nstar_mode = nstar_mode,
                        strip_trailing_punct = strip_trailing_punct)
      if (is.null(seq_node)) {
        seq_node <- f
      } else {
        seq_node <- cross_two(st, seq_node, f,
                              nstar_mode = nstar_mode,
                              strip_trailing_punct = strip_trailing_punct)
      }
    }

    if (is.null(node)) {
      node <- seq_node
    } else {
      node <- cross_two(st, node, seq_node,
                        nstar_mode = nstar_mode,
                        strip_trailing_punct = strip_trailing_punct)
    }
  }

  # If we somehow ended with a recurrent token, collapse to its base.
  if (factor_is_recurrent(node)) node <- node$base
  node
}

parse_pedigree <- function(st, s,
                           nstar_mode = c("use_count","bc_times"),
                           strip_trailing_punct = TRUE) {
  # Main recursive parser:
  #   - If /n/ exists at top level: split at max n (last tie), recurse, cross.
  #   - Otherwise parse using precedence rules.
  nstar_mode <- match.arg(nstar_mode)
  s <- normalize_ws(s)
  if (is.na(s) || s == "") return("0")

  # If the whole substring is wrapped in a single outer brace pair, strip and recurse.
  if (substr(s, 1L, 1L) == "{") {
    j <- find_matching_brace(s, 1L)
    if (j == nchar(s)) {
      inner <- substr(s, 2L, j - 1L)
      return(parse_pedigree(st, inner,
                            nstar_mode = nstar_mode,
                            strip_trailing_punct = strip_trailing_punct))
    }
  }

  cn <- find_top_level_crossnums(s)
  if (nrow(cn) > 0) {
    maxn <- max(cn$value)

    # Pick last occurrence of the maximum n (stable for weird strings with repeats)
    pick <- utils::tail(which(cn$value == maxn), 1L)
    spl <- split_at_span(s, cn$start[pick], cn$end[pick])

    # Per curator: left is P1 (female), right is P2 (male) at this cross step.
    left_node <- parse_pedigree(st, spl$left,
                                nstar_mode = nstar_mode,
                                strip_trailing_punct = strip_trailing_punct)
    right_node <- parse_pedigree(st, spl$right,
                                 nstar_mode = nstar_mode,
                                 strip_trailing_punct = strip_trailing_punct)

    return(cross_two(st, left_node, right_node,
                     nstar_mode = nstar_mode,
                     strip_trailing_punct = strip_trailing_punct))
  }

  # No cross numbers -> precedence parsing
  parse_no_crossnums(st, s,
                    nstar_mode = nstar_mode,
                    strip_trailing_punct = strip_trailing_punct)
}


#### 6) Convert state to data.frame + topological ordering .........................


state_to_df <- function(st) {
  ids <- ls(envir = st$ped)
  get_row <- function(id) {
    x <- get(id, envir = st$ped, inherits = FALSE)
    data.frame(ID = id, P1 = x$p1, P2 = x$p2, internal = x$internal,
               stringsAsFactors = FALSE)
  }
  do.call(rbind, lapply(ids, get_row))
}

order_pedigree <- function(ped_df) {
  # Ensure parents appear before offspring (required by many A-matrix builders).
  ped_df <- ped_df[, c("ID","P1","P2","internal")]
  ped_df$ID <- as.character(ped_df$ID)
  ped_df$P1 <- as.character(ped_df$P1)
  ped_df$P2 <- as.character(ped_df$P2)

  # Add any referenced parent not present as a founder.
  all_ids <- unique(ped_df$ID)
  parents <- unique(c(ped_df$P1, ped_df$P2))
  parents <- parents[parents != "0" & !is.na(parents) & nzchar(parents)]
  missing <- setdiff(parents, all_ids)
  if (length(missing) > 0) {
    ped_df <- rbind(ped_df,
                    data.frame(ID = missing, P1 = "0", P2 = "0", internal = FALSE,
                               stringsAsFactors = FALSE))
  }

  remaining <- ped_df
  ordered <- remaining[0, ]
  placed <- character()

  # Kahn-style iterative placement
  for (iter in seq_len(nrow(ped_df) + 10L)) {
    ok <- (remaining$P1 == "0" | remaining$P1 %in% placed) &
          (remaining$P2 == "0" | remaining$P2 %in% placed)

    if (!any(ok)) break
    batch <- remaining[ok, , drop = FALSE]
    ordered <- rbind(ordered, batch)
    placed <- c(placed, batch$ID)
    remaining <- remaining[!ok, , drop = FALSE]
    if (nrow(remaining) == 0) break
  }

  if (nrow(remaining) > 0) {
    stop("Could not topologically order pedigree (cycle or unresolved references). Remaining IDs: ",
         paste(utils::head(remaining$ID, 25), collapse=", "),
         if (nrow(remaining) > 25) " ..." else "")
  }

  ordered
}




############### 7) Public builder: Line × Pedigree -> expanded ID,P1,P2 table ............
#' @export
build_id_p1_p2 <- function(lines_df,
                           id_col = "Line",
                           ped_col = "Pedigree",
                           nstar_mode = c("use_count","bc_times"),
                           strip_trailing_punct = TRUE,
                           keep_internal = TRUE) {
  # Main "user-facing" function.
  #
  # lines_df: data.frame with columns:
  #   - id_col: line ID
  #   - ped_col: pedigree string
  #
  # Returns: topologically ordered data.frame(ID,P1,P2)
  #
  nstar_mode <- match.arg(nstar_mode)

  stopifnot(all(c(id_col, ped_col) %in% names(lines_df)))

  st <- new_ped_state()

  # Pre-register all line IDs as founders in case they appear as parents elsewhere.
  for (id in lines_df[[id_col]]) {
    id <- clean_parent_id(id, strip_trailing_punct = strip_trailing_punct)
    if (!is.na(id) && id != "") ensure_founder(st, id, strip_trailing_punct = strip_trailing_punct)
  }

  # Parse each pedigree
  for (k in seq_len(nrow(lines_df))) {
    line_id <- clean_parent_id(lines_df[[id_col]][k], strip_trailing_punct = strip_trailing_punct)
    ped_str <- lines_df[[ped_col]][k]

    if (is.na(line_id) || line_id == "") next

    node <- parse_pedigree(st, ped_str,
                           nstar_mode = nstar_mode,
                           strip_trailing_punct = strip_trailing_punct)

    # Attach parents to the real line ID:
    # If node is internal, copy its parents onto the line row (female/male).
    if (is_internal_x(node)) {
      par <- get_parents(st, node)
      set_parents(st, line_id, par$p1, par$p2, internal = FALSE, overwrite = TRUE)
    } else {
      # If the pedigree collapses to a simple founder token, keep as founder.
      ensure_founder(st, node, strip_trailing_punct = strip_trailing_punct)
      # Keep (0,0) for the line unless already set elsewhere.
      if (is.null(get_parents(st, line_id))) {
        set_parents(st, line_id, "0", "0", internal = FALSE, overwrite = TRUE)
      }
    }
  }

  ped_df <- state_to_df(st)
  ped_df <- order_pedigree(ped_df)

  if (!keep_internal) {
    ped_df <- ped_df[!ped_df$internal, , drop = FALSE]
  }

  ped_df[, c("ID","P1","P2")]
}


########## 8) Convenience: write to CSV from a file ...............................

#' @export
write_id_p1_p2_csv <- function(infile,
                               outfile = "ID_P1_P2.csv",
                               id_col = "Line",
                               ped_col = "Pedigree",
                               nstar_mode = c("use_count","bc_times"),
                               strip_trailing_punct = TRUE,
                               keep_internal = TRUE) {
  nstar_mode <- match.arg(nstar_mode)
  df <- utils::read.csv(infile, check.names = FALSE)
  ped <- build_id_p1_p2(df, id_col = id_col, ped_col = ped_col,
                       nstar_mode = nstar_mode,
                       strip_trailing_punct = strip_trailing_punct,
                       keep_internal = keep_internal)
  utils::write.csv(ped, outfile, row.names = FALSE, quote = FALSE)
  invisible(ped)
}


# End of the script

