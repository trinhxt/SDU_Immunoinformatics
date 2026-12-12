# ==============================================================================
# CLI Batch Exporter for OASpepDB Unified 4-File Package (DDA & DIA)
# Usage:
#   Rscript scripts/export_covid19_dda.R [Disease] [min_patients] [min_reads] [out_dir]
# Examples:
#   Rscript scripts/export_covid19_dda.R HIV 2 10 D:/OAS/Fasta-export
#   Rscript scripts/export_covid19_dda.R Celiac-Disease 2 10 D:/OAS/Fasta-export
# ==============================================================================
suppressPackageStartupMessages(library(duckdb))
suppressPackageStartupMessages(library(DBI))

args    <- commandArgs(trailingOnly = TRUE)
disease <- if (length(args) >= 1) args[1] else "COVID-19"
min_p   <- if (length(args) >= 2) as.integer(args[2]) else 2L
min_r   <- if (length(args) >= 3) as.integer(args[3]) else 10L
default_out <- if (dir.exists("D:/OAS/Fasta-export")) "D:/OAS/Fasta-export" else "Exports"
default_db  <- if (dir.exists("D:/OAS/unpaired/CDR3_db")) "D:/OAS/unpaired/CDR3_db" else if (dir.exists("CDR3_db")) "CDR3_db" else "../CDR3_db"
out_dir <- if (length(args) >= 4) args[4] else default_out
db_root <- Sys.getenv("OAS_DB_ROOT", unset = default_db)
data_dir <- if (dir.exists("data")) "data" else if (dir.exists("OASpepDB/data")) "OASpepDB/data" else "../data"

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
date_str <- format(Sys.Date(), "%Y%m%d")

fasta_file    <- normalizePath(file.path(out_dir, sprintf("OAS_%s_%s.fasta", disease, date_str)), winslash = "/", mustWork = FALSE)
metadata_file <- normalizePath(file.path(out_dir, sprintf("OAS_%s_metadata_%s.parquet", disease, date_str)), winslash = "/", mustWork = FALSE)
peptides_file <- normalizePath(file.path(out_dir, sprintf("OAS_%s_peptides_%s.parquet", disease, date_str)), winslash = "/", mustWork = FALSE)
report_file   <- normalizePath(file.path(out_dir, sprintf("OAS_%s_%s.txt", disease, date_str)), winslash = "/", mustWork = FALSE)

con <- dbConnect(duckdb::duckdb())
path_pattern <- sprintf("%s/Disease=%s/**/*.parquet", gsub("\\\\", "/", db_root), disease)
where_clause <- sprintf("Disease = '%s' AND N_Patients >= %d AND Redundancy >= %d", disease, min_p, min_r)

cat(sprintf("[1/4] Exporting Unified Micro-cassette FASTA (DDA & DIA) -> %s\n", fasta_file))
sql_fasta <- sprintf("
  COPY (
    SELECT 
      '>sp|' || clonotype_id || '|' || clonotype_id || 
      ' OAS CDR3 Micro-cassette Disease=' || FIRST(Disease) || 
      ' N_Patients=' || CAST(MAX(N_Patients) AS VARCHAR) || 
      ' Redundancy=' || CAST(SUM(Redundancy) AS VARCHAR) || 
      ' OS=Homo sapiens OX=9606 GN=' || 
      CASE 
        WHEN FIRST(v_call) LIKE 'IGL%%%%' OR FIRST(j_call) LIKE 'IGL%%%%' THEN 'IGL'
        WHEN FIRST(v_call) LIKE 'IGK%%%%' OR FIRST(j_call) LIKE 'IGK%%%%' THEN 'IGK'
        ELSE 'IGH'
      END || 
      ' PE=4 SV=1\n' || replace(cdr3_cassette, 'I', 'L') AS fasta_record
    FROM read_parquet('%s', hive_partitioning=true)
    WHERE %s
    GROUP BY clonotype_id, cdr3_cassette
    ORDER BY MAX(N_Patients) DESC, SUM(Redundancy) DESC
  ) TO '%s' (FORMAT CSV, HEADER FALSE, QUOTE '', ESCAPE '');
", path_pattern, where_clause, fasta_file)
dbExecute(con, sql_fasta)

crap_path <- file.path(data_dir, "cRAP.fasta")
if (file.exists(crap_path)) file.append(fasta_file, crap_path)

uniprot_path <- file.path(data_dir, "Uniprot_SP_canonical_2026_09_14.fasta")
if (file.exists(uniprot_path)) file.append(fasta_file, uniprot_path)

n_cassettes <- as.integer(dbGetQuery(con, sprintf(
  "SELECT COUNT(*) AS n FROM (SELECT clonotype_id FROM read_parquet('%s', hive_partitioning=true) WHERE %s GROUP BY clonotype_id, cdr3_cassette);",
  path_pattern, where_clause
))$n[1])

entrap_path <- file.path(data_dir, "entrapment_cassettes_orthogonal.fasta")
if (!file.exists(entrap_path)) entrap_path <- file.path(data_dir, "entrapment_cassettes.fasta")
actual_n <- 0L
if (file.exists(entrap_path)) {
  target_entrap <- max(100L, as.integer(floor((n_cassettes * 0.01) / 100 + 0.5) * 100))
  entrap_lines <- readLines(entrap_path, encoding = "UTF-8", warn = FALSE)
  hdr_idx <- grep("^>", entrap_lines)
  actual_n <- min(target_entrap, length(hdr_idx))
  end_l <- if (actual_n < length(hdr_idx)) (hdr_idx[actual_n + 1] - 1) else length(entrap_lines)
  tmp_e <- tempfile(fileext = ".fasta")
  writeLines(entrap_lines[1:end_l], con = tmp_e, useBytes = TRUE)
  file.append(fasta_file, tmp_e)
  unlink(tmp_e)
}

cat(sprintf("[2/4] Exporting Metadata Parquet -> %s\n", metadata_file))
dbExecute(con, sprintf("
  COPY (
    SELECT clonotype_id, cdr3_cassette, cdr3_aa, cdr3_len, fr3_tail, fwr4_aa, isotype_tail,
           tryptic_peptides, v_call, d_call, j_call, v_identity, Redundancy, N_Patients,
           Data_file, Disease, BSource, BType, Isotype
    FROM read_parquet('%s', hive_partitioning=true)
    WHERE %s
    ORDER BY N_Patients DESC, Redundancy DESC
  ) TO '%s' (FORMAT PARQUET, COMPRESSION ZSTD);
", path_pattern, where_clause, metadata_file))

cat(sprintf("[3/4] Exporting Peptides Parquet -> %s\n", peptides_file))
dbExecute(con, sprintf("
  COPY (
    SELECT 
      'PEP_' || SUBSTR(MD5(pep), 1, 10) AS peptide_id,
      pep AS tryptic_peptide,
      replace(pep, 'I', 'L') AS isobaric_peptide,
      length(pep) AS peptide_len,
      FIRST(Disease) AS Disease,
      MAX(N_Patients) AS N_Patients,
      SUM(Redundancy) AS Redundancy,
      FIRST(v_call) AS v_call,
      FIRST(j_call) AS j_call,
      CASE 
        WHEN FIRST(v_call) LIKE 'IGL%%%%' OR FIRST(j_call) LIKE 'IGL%%%%' THEN 'IGL'
        WHEN FIRST(v_call) LIKE 'IGK%%%%' OR FIRST(j_call) LIKE 'IGK%%%%' THEN 'IGK'
        ELSE 'IGH'
      END AS Locus
    FROM (
      SELECT Disease, N_Patients, Redundancy, v_call, j_call,
             unnest(string_split(tryptic_peptides, ';')) AS pep
      FROM read_parquet('%s', hive_partitioning=true)
      WHERE %s
    )
    WHERE length(pep) >= 7
    GROUP BY pep
    ORDER BY MAX(N_Patients) DESC, SUM(Redundancy) DESC
  ) TO '%s' (FORMAT PARQUET, COMPRESSION ZSTD);
", path_pattern, where_clause, peptides_file))

cat(sprintf("[4/4] Writing Audit Summary Report -> %s\n", report_file))
n_peps <- as.integer(dbGetQuery(con, sprintf("SELECT COUNT(*) AS n FROM read_parquet('%s');", peptides_file))$n[1])
writeLines(c(
  "================================================================================",
  "  OASpepDB: CLI UNIFIED EXPORT AUDIT REPORT",
  "================================================================================",
  sprintf("Generated On:           %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  sprintf("Disease Target:         %s (N_Patients >= %d, Redundancy >= %d)", disease, min_p, min_r),
  sprintf("Unified Micro-Cassettes:%s (+ %d Camelid Entrapment PE=4 + Swiss-Prot/cRAP PE=1)", format(n_cassettes, big.mark = ","), actual_n),
  sprintf("Indexed CDR3 Peptides:  %s", format(n_peps, big.mark = ",")),
  sprintf("1. Unified FASTA:       %s", basename(fasta_file)),
  sprintf("2. Metadata Parquet:    %s", basename(metadata_file)),
  sprintf("3. Peptides Parquet:    %s", basename(peptides_file)),
  sprintf("4. Audit Report:        %s", basename(report_file)),
  "================================================================================"
), con = report_file)

dbDisconnect(con, shutdown = TRUE)
cat(sprintf("Done! %s cassettes (%s bytes FASTA).\n", format(n_cassettes, big.mark = ","), format(file.info(fasta_file)$size, big.mark = ",")))
