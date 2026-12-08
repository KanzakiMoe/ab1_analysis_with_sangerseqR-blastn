#!/usr/bin/env Rscript
# Sanger (.ab1 + optional .seq) QC & BLAST pipeline.
# R is required
# Input folder: /raw_data
# Output folder: /result
# Tools & DB: /.tools (R-library, NCBI BLAST+, 16S DB)
#
# Quick start (R console or RStudio):
#   source("path/to/sanger_blast.R")
# Quick start (terminal / PowerShell / CMD):
#   Rscript sanger_blast.R

options(timeout = max(900, getOption("timeout", 60)))

# -------------------- 1. Script Directory & Auto-Bootstrap --------------------
.detect_script_context <- function() {
  sourced <- sys.nframe() > 0L && !is.null(sys.frame(1)$ofile)
  if (sourced) {
    script_file <- sys.frame(1)$ofile
  } else {
    file_arg <- grep("^--file=", commandArgs(), value = TRUE)
    script_file <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else NA_character_
  }
  script_dir <- if (!is.na(script_file) && nzchar(script_file)) {
    dirname(normalizePath(script_file, winslash = "/", mustWork = FALSE))
  } else {
    normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  }
  list(sourced = sourced, script_file = script_file, script_dir = script_dir)
}

.safe_download <- function(url, dest) {
  message("Downloading: ", url)
  status <- tryCatch(
    download.file(url, destfile = dest, mode = "wb", quiet = FALSE),
    error = function(e) 1L
  )
  if (!identical(as.integer(status), 0L) || !file.exists(dest) || file.info(dest)$size <= 0) {
    if (file.exists(dest)) unlink(dest)
    stop("Download failed: ", url)
  }
  invisible(dest)
}

.safe_untar <- function(tarfile, exdir) {
  dir.create(exdir, recursive = TRUE, showWarnings = FALSE)
  res <- tryCatch(untar(tarfile, exdir = exdir), error = function(e) 1L)
  if (!identical(as.integer(res), 0L)) {
    res <- untar(tarfile, exdir = exdir, tar = "internal")
  }
  if (!identical(as.integer(res), 0L)) {
    stop("Failed to extract archive: ", tarfile)
  }
  invisible(exdir)
}

.ensure_r_packages <- function(tools_dir) {
  local_lib <- file.path(tools_dir, "R-library")
  dir.create(local_lib, recursive = TRUE, showWarnings = FALSE)
  .libPaths(unique(c(local_lib, .libPaths())))

  if (requireNamespace("sangerseqR", quietly = TRUE)) {
    return(invisible(TRUE))
  }

  message("First-time setup: installing R dependencies (shiny, BiocManager, sangerseqR) into ", local_lib)
  pkg_type <- if (.Platform$OS.type == "windows") "binary" else getOption("pkgType")
  cran_mirrors <- unique(c(
    getOption("sanger_blast.cran", "https://cloud.r-project.org"),
    "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"
  ))

  install_cran_pkg <- function(pkgs) {
    for (repo in cran_mirrors) {
      ok <- tryCatch({
        install.packages(pkgs, lib = local_lib, repos = repo, type = pkg_type, dependencies = TRUE)
        all(vapply(pkgs, requireNamespace, logical(1), quietly = TRUE))
      }, error = function(e) FALSE)
      if (ok) return(TRUE)
    }
    FALSE
  }

  need_cran <- c("shiny", "BiocManager")[!vapply(c("shiny", "BiocManager"), requireNamespace, logical(1), quietly = TRUE)]
  if (length(need_cran)) {
    if (!install_cran_pkg(need_cran)) {
      stop("Failed to install CRAN packages: ", paste(need_cran, collapse = ", "))
    }
  }

  if (!requireNamespace("sangerseqR", quietly = TRUE)) {
    options(repos = c(CRAN = cran_mirrors[1]))
    BiocManager::install("sangerseqR", lib = local_lib, ask = FALSE, update = FALSE)
  }

  if (!requireNamespace("sangerseqR", quietly = TRUE)) {
    stop("Automatic installation of 'sangerseqR' failed. Check internet connection or run warnings().")
  }
  invisible(TRUE)
}

.find_local_blastn <- function(blast_dir) {
  if (!dir.exists(blast_dir)) return(NA_character_)
  exe_name <- if (.Platform$OS.type == "windows") "^blastn\\.exe$" else "^blastn$"
  hits <- list.files(blast_dir, pattern = exe_name, recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (length(hits)) normalizePath(hits[1], winslash = "/") else NA_character_
}

.ensure_blastn <- function(tools_dir, blastn_bin = NULL) {
  if (!is.null(blastn_bin) && nzchar(blastn_bin)) {
    if (file.exists(blastn_bin)) return(normalizePath(blastn_bin, winslash = "/"))
    found <- Sys.which(blastn_bin)
    if (nzchar(found)) return(normalizePath(unname(found), winslash = "/"))
    stop("Specified blastn binary not found: ", blastn_bin)
  }

  on_path <- Sys.which("blastn")
  if (nzchar(on_path)) return(normalizePath(unname(on_path), winslash = "/"))

  blast_dir <- file.path(tools_dir, "blast")
  existing <- .find_local_blastn(blast_dir)
  if (!is.na(existing)) return(existing)

  message("First-time setup: downloading NCBI BLAST+ into ", blast_dir)
  base_url <- "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/"
  listing <- tryCatch(readLines(base_url, warn = FALSE), error = function(e) {
    stop("Cannot reach NCBI BLAST+ download index (", base_url, "): ", conditionMessage(e))
  })
  listing_text <- paste(listing, collapse = "\n")

  sysname <- tolower(Sys.info()[["sysname"]])
  machine <- tolower(Sys.info()[["machine"]])
  is_arm  <- grepl("arm|aarch64", machine)

  patterns <- if (.Platform$OS.type == "windows") {
    c("ncbi-blast-[0-9.]+\\+-[^\"'<>\\s]*win64\\.tar\\.gz")
  } else if (grepl("darwin", sysname)) {
    if (is_arm) {
      c("ncbi-blast-[0-9.]+\\+-[^\"'<>\\s]*(aarch64|arm64)[^\"'<>\\s]*macosx\\.tar\\.gz",
        "ncbi-blast-[0-9.]+\\+-[^\"'<>\\s]*x64-macosx\\.tar\\.gz")
    } else {
      c("ncbi-blast-[0-9.]+\\+-[^\"'<>\\s]*x64-macosx\\.tar\\.gz")
    }
  } else {
    if (is_arm) {
      c("ncbi-blast-[0-9.]+\\+-[^\"'<>\\s]*aarch64-linux\\.tar\\.gz",
        "ncbi-blast-[0-9.]+\\+-[^\"'<>\\s]*x64-linux\\.tar\\.gz")
    } else {
      c("ncbi-blast-[0-9.]+\\+-[^\"'<>\\s]*x64-linux\\.tar\\.gz")
    }
  }

  tar_name <- NA_character_
  for (pat in patterns) {
    m <- regmatches(listing_text, regexpr(pat, listing_text, perl = TRUE))
    if (length(m) && nzchar(m[1])) {
      tar_name <- m[1]
      break
    }
  }
  if (is.na(tar_name)) {
    stop("Could not locate a matching NCBI BLAST+ archive for ", sysname, " (", machine, ") at ", base_url)
  }

  tmp_tgz <- tempfile(fileext = ".tar.gz")
  on.exit(if (file.exists(tmp_tgz)) unlink(tmp_tgz), add = TRUE)
  .safe_download(paste0(base_url, tar_name), tmp_tgz)

  stage_dir <- file.path(tools_dir, ".blast_stage")
  if (dir.exists(stage_dir)) unlink(stage_dir, recursive = TRUE)
  .safe_untar(tmp_tgz, stage_dir)

  if (dir.exists(blast_dir)) unlink(blast_dir, recursive = TRUE)
  file.rename(stage_dir, blast_dir)

  exe <- .find_local_blastn(blast_dir)
  if (is.na(exe)) stop("NCBI BLAST+ extracted, but blastn executable was not found in ", blast_dir)
  if (.Platform$OS.type != "windows") Sys.chmod(exe, mode = "0755")
  exe
}

.db_exists <- function(db_prefix) {
  any(file.exists(paste0(db_prefix, c(".nin", ".nal", ".ndb", ".00.nin", ".00.ndb"))))
}

.ensure_16s_database <- function(tools_dir, db_prefix = NULL, remote = FALSE) {
  if (isTRUE(remote)) {
    return(if (!is.null(db_prefix) && nzchar(db_prefix)) db_prefix else "nt")
  }
  if (!is.null(db_prefix) && nzchar(db_prefix)) {
    if (!.db_exists(db_prefix)) {
      stop("Specified local BLAST database not found at prefix: ", db_prefix)
    }
    return(normalizePath(db_prefix, winslash = "/", mustWork = FALSE))
  }

  db_dir <- file.path(tools_dir, "database")
  default_prefix <- file.path(db_dir, "16S_ribosomal_RNA")
  if (.db_exists(default_prefix)) {
    return(normalizePath(default_prefix, winslash = "/", mustWork = FALSE))
  }

  message("First-time setup: downloading NCBI 16S_ribosomal_RNA database into ", db_dir)
  db_url <- "https://ftp.ncbi.nlm.nih.gov/blast/db/16S_ribosomal_RNA.tar.gz"
  tmp_tgz <- tempfile(fileext = ".tar.gz")
  on.exit(if (file.exists(tmp_tgz)) unlink(tmp_tgz), add = TRUE)
  .safe_download(db_url, tmp_tgz)

  stage_dir <- file.path(tools_dir, ".db_stage")
  if (dir.exists(stage_dir)) unlink(stage_dir, recursive = TRUE)
  .safe_untar(tmp_tgz, stage_dir)

  if (dir.exists(db_dir)) unlink(db_dir, recursive = TRUE)
  file.rename(stage_dir, db_dir)

  if (!.db_exists(default_prefix)) {
    stop("16S database extracted, but expected BLAST index files were not found in ", db_dir)
  }
  normalizePath(default_prefix, winslash = "/", mustWork = FALSE)
}

# -------------------- 2. Sequence Parsing, QC & Summary --------------------
.extract_ab1_calls <- function(abi) {
  for (tag_num in c(2L, 1L)) {
    pcon_key <- paste0("PCON.", tag_num)
    pbas_key <- paste0("PBAS.", tag_num)
    if (!is.null(abi@data[[pcon_key]]) && !is.null(abi@data[[pbas_key]])) {
      q <- as.integer(abi@data[[pcon_key]])
      tag <- abi@directory@name == "PBAS" & abi@directory@tagnumber == tag_num
      if (sum(tag) == 1L && abi@directory@numelements[tag] == length(q)) {
        bases <- substr(paste0(abi@data[[pbas_key]], collapse = ""), 1L, length(q))
        return(list(bases = toupper(bases), q = q, track = tag_num))
      }
    }
  }
  stop("Could not find matching PBAS/PCON tracks in AB1 file.")
}

.read_seq_file <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[!grepl("^>", lines)]
  toupper(gsub("[[:space:]]", "", paste0(lines, collapse = "")))
}

# Retain the longest contiguous run of sliding windows with mean Q >= min_mean_q,
# then trim both ends inward until bases meet Q >= end_q.
trim_read <- function(q, window = 20L, min_mean_q = 25, end_q = 20L) {
  window <- as.integer(window)
  if (length(q) < window || window < 1L) return(integer())
  sums <- diff(c(0, cumsum(as.numeric(q))), lag = window)
  runs <- rle(sums >= window * min_mean_q)
  passing <- which(runs$values)
  if (!length(passing)) return(integer())
  best <- passing[which.max(runs$lengths[passing])]
  last <- cumsum(runs$lengths)[best]
  span <- seq.int(last - runs$lengths[best] + 1L, last + window - 1L)
  keep <- span[q[span] >= end_q]
  if (!length(keep)) return(integer())
  range(keep)
}

.build_blast_summary <- function(qc_df, hits_path) {
  base_cols <- c("hit_count", "tied_top_hits", "top_saccver", "top_pident",
                 "top_nident", "top_align_len", "top_qcovhsp", "top_evalue",
                 "top_bitscore", "top_stitle", "tied_titles")
  empty_summary <- qc_df
  for (col in base_cols) empty_summary[[col]] <- NA
  empty_summary$hit_count <- 0L
  empty_summary$tied_top_hits <- 0L

  if (!file.exists(hits_path)) return(empty_summary)
  raw_lines <- readLines(hits_path, warn = FALSE)
  data_lines <- raw_lines[!grepl("^#", raw_lines) & nzchar(trimws(raw_lines))]
  if (!length(data_lines)) return(empty_summary)

  col_names <- c("sample", "saccver", "stitle", "qlen", "length", "nident",
                 "mismatch", "gaps", "qstart", "qend", "qcovhsp", "pident",
                 "evalue", "bitscore")
  hits_df <- read.delim(
    text = paste(data_lines, collapse = "\n"),
    header = FALSE,
    col.names = col_names,
    stringsAsFactors = FALSE,
    quote = ""
  )

  per_sample <- lapply(split(hits_df, hits_df$sample), function(df) {
    df <- df[order(-df$bitscore, -df$nident, df$evalue, -df$pident), , drop = FALSE]
    top <- df[1L, , drop = FALSE]
    tied_mask <- df$bitscore == top$bitscore & df$nident == top$nident
    tied_df <- df[tied_mask, , drop = FALSE]
    tied_titles <- if (nrow(tied_df) > 1L) {
      paste(head(unique(tied_df$stitle), 5L), collapse = " ; ")
    } else {
      ""
    }
    data.frame(
      sample        = top$sample,
      hit_count     = nrow(df),
      tied_top_hits = nrow(tied_df),
      top_saccver   = top$saccver,
      top_pident    = top$pident,
      top_nident    = top$nident,
      top_align_len = top$length,
      top_qcovhsp   = top$qcovhsp,
      top_evalue    = top$evalue,
      top_bitscore  = top$bitscore,
      top_stitle    = top$stitle,
      tied_titles   = tied_titles,
      stringsAsFactors = FALSE
    )
  })

  top_df <- do.call(rbind, per_sample)
  merged <- merge(qc_df, top_df, by = "sample", all.x = TRUE, sort = FALSE)
  merged$hit_count[is.na(merged$hit_count)] <- 0L
  merged$tied_top_hits[is.na(merged$tied_top_hits)] <- 0L
  merged[match(qc_df$sample, merged$sample), , drop = FALSE]
}

# -------------------- 3. Main Pipeline Function --------------------
run_sanger_blast <- function(
  read_dir        = file.path(.ctx$script_dir, "raw_data"),
  out_dir         = file.path(.ctx$script_dir, "result"),
  db              = NULL,
  tools_dir       = file.path(.ctx$script_dir, ".tools"),
  recursive       = FALSE,
  window          = 20L,
  min_mean_q      = 25,
  end_q           = 20L,
  min_len         = 100L,
  seq_check       = c("warn", "strict", "ignore"),
  task            = "megablast",
  evalue          = 1e-10,
  max_target_seqs = 100L,
  max_hsps        = 1L,
  threads         = 4L,
  remote          = FALSE,
  blastn_bin      = NULL
) {
  seq_check <- match.arg(seq_check)

  # Ensure input directory exists with a clear prompt if empty
  if (!dir.exists(read_dir)) {
    dir.create(read_dir, recursive = TRUE, showWarnings = FALSE)
    stop("Created empty input folder: ", read_dir,
         "\nPlease put your .ab1 (and optional .seq) files into 'raw_data/' and run again.")
  }

  reads <- sort(list.files(
    read_dir,
    pattern = "\\.ab1$",
    full.names = TRUE,
    ignore.case = TRUE,
    recursive = recursive
  ))
  if (!length(reads)) {
    stop("No .ab1 files found in: ", read_dir,
         "\nPlease place your .ab1 files inside 'raw_data/' and run again.")
  }

  # Auto-install R dependencies, NCBI BLAST+, and 16S database on first run
  dir.create(tools_dir, recursive = TRUE, showWarnings = FALSE)
  .ensure_r_packages(tools_dir)
  suppressPackageStartupMessages(library(sangerseqR))
  blastn <- .ensure_blastn(tools_dir, blastn_bin = blastn_bin)
  db_resolved <- .ensure_16s_database(tools_dir, db_prefix = db, remote = remote)

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  base_ids <- tools::file_path_sans_ext(basename(reads))
  if (anyDuplicated(base_ids)) {
    rel <- sub(paste0("^", normalizePath(read_dir, winslash = "/"), "/?"), "",
               normalizePath(reads, winslash = "/"))
    sample_ids <- gsub("[/\\\\]", "__", tools::file_path_sans_ext(rel))
  } else {
    sample_ids <- base_ids
  }

  message("Processing ", length(reads), " AB1 file(s) from: ", read_dir)
  fasta <- character()
  qc_rows <- vector("list", length(reads))

  for (i in seq_along(reads)) {
    file <- reads[i]
    id   <- sample_ids[i]

    res <- tryCatch({
      abi   <- read.abif(file)
      calls <- .extract_ab1_calls(abi)
      bases <- calls$bases
      q     <- calls$q

      seq_status <- "SKIPPED"
      if (seq_check != "ignore") {
        seq_file <- file.path(dirname(file), paste0(tools::file_path_sans_ext(basename(file)), ".seq"))
        if (!file.exists(seq_file)) {
          seq_status <- "NO_SEQ"
          if (seq_check == "strict") stop("Missing paired .seq file: ", seq_file)
        } else {
          seq_txt <- .read_seq_file(seq_file)
          if (identical(bases, seq_txt)) {
            seq_status <- "MATCH"
          } else {
            seq_status <- "MISMATCH"
            if (seq_check == "strict") stop("Sequence mismatch between .ab1 and .seq: ", id)
            warning("Sequence mismatch for ", id, " (continuing with AB1 base calls).")
          }
        }
      }

      ends <- trim_read(q, window = window, min_mean_q = min_mean_q, end_q = end_q)
      size <- 0L
      mean_q_trimmed <- NA_real_
      trimmed_seq <- NA_character_
      status <- "FAIL_QC"

      if (length(ends) == 2L) {
        size <- ends[2L] - ends[1L] + 1L
        mean_q_trimmed <- round(mean(q[ends[1L]:ends[2L]]), 2)
        if (size >= as.integer(min_len)) {
          trimmed_seq <- substr(bases, ends[1L], ends[2L])
          status <- "PASS"
        } else {
          status <- paste0("TOO_SHORT(<", min_len, ")")
        }
      }

      list(
        qc = data.frame(
          sample         = id,
          file           = basename(file),
          raw_bp         = length(q),
          raw_Q20_bases  = sum(q >= 20L),
          start          = if (length(ends) == 2L) ends[1L] else NA_integer_,
          end            = if (length(ends) == 2L) ends[2L] else NA_integer_,
          retained_bp    = size,
          mean_q_trimmed = mean_q_trimmed,
          seq_check      = seq_status,
          status         = status,
          stringsAsFactors = FALSE
        ),
        seq = trimmed_seq
      )
    }, error = function(e) {
      if (seq_check == "strict" && grepl("Sequence mismatch|Missing paired", conditionMessage(e))) {
        stop(e)
      }
      warning("Error processing ", id, ": ", conditionMessage(e))
      list(
        qc = data.frame(
          sample         = id,
          file           = basename(file),
          raw_bp         = NA_integer_,
          raw_Q20_bases  = NA_integer_,
          start          = NA_integer_,
          end            = NA_integer_,
          retained_bp    = 0L,
          mean_q_trimmed = NA_real_,
          seq_check      = "ERROR",
          status         = paste("ERROR:", conditionMessage(e)),
          stringsAsFactors = FALSE
        ),
        seq = NA_character_
      )
    })

    qc_rows[[i]] <- res$qc
    if (!is.na(res$seq) && nzchar(res$seq)) {
      fasta <- c(fasta, paste0(">", id), res$seq)
    }
  }

  qc_df <- do.call(rbind, qc_rows)
  write.csv(qc_df, file.path(out_dir, "qc.csv"), row.names = FALSE, na = "")

  query_path <- normalizePath(file.path(out_dir, "trimmed.fasta"), winslash = "/", mustWork = FALSE)
  writeLines(fasta, query_path)

  hits_path <- normalizePath(file.path(out_dir, "blast_hits.tsv"), winslash = "/", mustWork = FALSE)
  if (!length(fasta)) {
    writeLines("# No reads passed quality filtering.", hits_path)
  } else {
    fields <- "7 qseqid saccver stitle qlen length nident mismatch gaps qstart qend qcovhsp pident evalue bitscore"
    blast_args <- c(
      "-task", task,
      "-query", shQuote(query_path),
      "-db", shQuote(db_resolved),
      "-evalue", as.character(evalue),
      "-max_target_seqs", as.character(as.integer(max_target_seqs)),
      "-max_hsps", as.character(as.integer(max_hsps)),
      "-outfmt", shQuote(fields),
      "-out", shQuote(hits_path)
    )
    if (isTRUE(remote)) {
      blast_args <- c(blast_args, "-remote")
    } else {
      blast_args <- c(blast_args, "-num_threads", as.character(as.integer(threads)))
    }

    message("Running BLAST (", length(fasta) / 2L, " passed sequence(s))...")
    exit_code <- system2(blastn, blast_args)
    if (exit_code != 0L) stop("BLAST failed with exit code ", exit_code)
  }

  summary_df <- .build_blast_summary(qc_df, hits_path)
  write.csv(summary_df, file.path(out_dir, "blast_summary.csv"), row.names = FALSE, na = "")

  # Record environment & parameter metadata for reproducibility
  blast_ver <- tryCatch(
    paste(system2(blastn, "-version", stdout = TRUE, stderr = TRUE), collapse = " | "),
    error = function(e) "unknown"
  )
  run_info <- c(
    paste0("timestamp: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste0("R_version: ", R.version.string),
    paste0("sangerseqR_version: ", as.character(packageVersion("sangerseqR"))),
    paste0("blastn_path: ", blastn),
    paste0("blastn_version: ", blast_ver),
    paste0("database: ", db_resolved, if (isTRUE(remote)) " (remote)" else " (local)"),
    paste0("read_dir: ", normalizePath(read_dir, winslash = "/", mustWork = FALSE)),
    paste0("out_dir: ", normalizePath(out_dir, winslash = "/", mustWork = FALSE)),
    paste0("qc_params: window=", window, ", min_mean_q=", min_mean_q, ", end_q=", end_q, ", min_len=", min_len, ", seq_check=", seq_check),
    paste0("blast_params: task=", task, ", evalue=", evalue, ", max_target_seqs=", max_target_seqs, ", max_hsps=", max_hsps)
  )
  writeLines(run_info, file.path(out_dir, "run_info.txt"))

  message("Done! Results written to: ", normalizePath(out_dir, winslash = "/", mustWork = FALSE))
  invisible(list(qc = qc_df, summary = summary_df, out_dir = out_dir))
}

# -------------------- 4. CLI Parser & Auto Entry Point --------------------
.print_usage <- function() {
  cat(paste0(
    "Usage:\n",
    "  Rscript sanger_blast.R                         # Auto mode: ./raw_data -> ./result\n",
    "  Rscript sanger_blast.R [options]\n\n",
    "Options:\n",
    "  --reads DIR           Input folder (default: <script_dir>/raw_data)\n",
    "  --out DIR             Output folder (default: <script_dir>/result)\n",
    "  --db PREFIX           Custom local BLAST DB prefix (default: auto-download 16S_ribosomal_RNA)\n",
    "  --tools DIR           Tool/library cache folder (default: <script_dir>/.tools)\n",
    "  --recursive           Scan raw_data subdirectories recursively\n",
    "  --window INT          Sliding window size in bp (default: 20)\n",
    "  --min-mean-q NUM      Minimum mean Phred Q per window (default: 25)\n",
    "  --end-q INT           Minimum Phred Q at trimmed ends (default: 20)\n",
    "  --min-len INT         Minimum retained length in bp (default: 100)\n",
    "  --seq-check MODE      Check .ab1 vs .seq: warn | strict | ignore (default: warn)\n",
    "  --task NAME           BLAST task: megablast | blastn | dc-megablast (default: megablast)\n",
    "  --evalue NUM          E-value cutoff (default: 1e-10)\n",
    "  --max-targets INT     Max target sequences per query (default: 100)\n",
    "  --max-hsps INT        Max HSPs per subject (default: 1)\n",
    "  --threads INT         CPU threads for local BLAST (default: 4)\n",
    "  --remote              Use NCBI remote BLAST instead of local DB\n",
    "  --blast-bin PATH      Explicit path to blastn executable\n",
    "  -h, --help            Show this help message\n"
  ))
}

.parse_cli_args <- function(args) {
  opts <- list()
  i <- 1L
  while (i <= length(args)) {
    a <- args[i]
    if (a %in% c("-h", "--help")) {
      opts$help <- TRUE
      return(opts)
    }
    if (!grepl("^--", a)) stop("Unexpected positional argument: ", a, " (use --help for usage)")
    if (grepl("=", a, fixed = TRUE)) {
      key <- sub("^--([^=]+)=.*$", "\\1", a)
      val <- sub("^--[^=]+=(.*)$", "\\1", a)
    } else {
      key <- sub("^--", "", a)
      if (key %in% c("recursive", "remote")) {
        val <- TRUE
      } else {
        if (i == length(args)) stop("Missing value for option: ", a)
        i <- i + 1L
        val <- args[i]
      }
    }
    opts[[key]] <- val
    i <- i + 1L
  }
  opts
}

.ctx <- .detect_script_context()

.main <- function() {
  if (.ctx$sourced) {
    if (isTRUE(getOption("sanger_blast.autorun", TRUE))) {
      return(run_sanger_blast())
    }
    return(invisible(NULL))
  }

  raw_args <- commandArgs(trailingOnly = TRUE)
  if (!length(raw_args)) {
    return(run_sanger_blast())
  }

  o <- .parse_cli_args(raw_args)
  if (isTRUE(o$help)) {
    .print_usage()
    quit(status = 0L)
  }

  run_sanger_blast(
    read_dir        = if (!is.null(o$reads))         o$reads                       else file.path(.ctx$script_dir, "raw_data"),
    out_dir         = if (!is.null(o$out))           o$out                         else file.path(.ctx$script_dir, "result"),
    db              = if (!is.null(o$db))            o$db                          else NULL,
    tools_dir       = if (!is.null(o$tools))         o$tools                       else file.path(.ctx$script_dir, ".tools"),
    recursive       = isTRUE(o$recursive),
    window          = if (!is.null(o$window))        as.integer(o$window)          else 20L,
    min_mean_q      = if (!is.null(o[["min-mean-q"]])) as.numeric(o[["min-mean-q"]]) else 25,
    end_q           = if (!is.null(o[["end-q"]]))    as.integer(o[["end-q"]])      else 20L,
    min_len         = if (!is.null(o[["min-len"]]))  as.integer(o[["min-len"]])    else 100L,
    seq_check       = if (!is.null(o[["seq-check"]])) o[["seq-check"]]             else "warn",
    task            = if (!is.null(o$task))          o$task                        else "megablast",
    evalue          = if (!is.null(o$evalue))        as.numeric(o$evalue)          else 1e-10,
    max_target_seqs = if (!is.null(o[["max-targets"]])) as.integer(o[["max-targets"]]) else 100L,
    max_hsps        = if (!is.null(o[["max-hsps"]])) as.integer(o[["max-hsps"]])   else 1L,
    threads         = if (!is.null(o$threads))       as.integer(o$threads)         else 4L,
    remote          = isTRUE(o$remote),
    blastn_bin      = o[["blast-bin"]]
  )
}

.main()
