# Run the full pedigree pipeline from CSV input to output tables.


#' @export
run_pedigree_pipeline <- function(infile,
                                  out_ped_csv = "ID_P1_P2.csv",
                                  out_token_csv = "legacy_slash_tokens_report.csv",
                                  tokens_to_atomize = character(),
                                  id_col = "Line",
                                  ped_col = "Pedigree",
                                  nstar_mode = c("use_count", "bc_times"),
                                  keep_internal = TRUE) {
  nstar_mode <- match.arg(nstar_mode)

  df <- utils::read.csv(infile, check.names = FALSE)
  token_report <- write_token_report(
    df,
    out_csv = out_token_csv,
    pedigree_col = ped_col,
    line_col = id_col,
    min_segments = 3
  )

  df2 <- atomize_df_pedigrees(df, tokens_to_atomize = tokens_to_atomize, pedigree_col = ped_col)

  ped_table <- build_id_p1_p2(
    df2,
    id_col = id_col,
    ped_col = ped_col,
    nstar_mode = nstar_mode,
    keep_internal = keep_internal
  )

  utils::write.csv(ped_table, out_ped_csv, row.names = FALSE, quote = FALSE)

  list(token_report = token_report, ped_table = ped_table)
}

# Script ends here
