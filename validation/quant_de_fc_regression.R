#!/usr/bin/env Rscript
# 真实 featureCounts 命令行验证；不安装软件，不调用 Rsubread。
# Rscript quant_de_fc_regression.R --feature-counts /path/to/featureCounts
main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  feature_counts <- if (length(args)) args[2L] else Sys.which("featureCounts")
  samtools <- Sys.which("samtools")
  stopifnot(nzchar(feature_counts), file.exists(feature_counts), nzchar(samtools))
  work <- tempfile("bookstyle-featurecounts-")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  gtf <- file.path(work, "genes.gtf")
  exons <- data.frame(gene = c("g1", "g1", "g1", "g2", "zero", "g3"),
                      tx = c("t1", "t1", "t1b", "t2", "tz", "t3"),
                      start = c(101, 201, 131, 401, 801, 1001),
                      end = c(150, 240, 160, 600, 900, 1100),
                      strand = c("+", "+", "+", "-", "+", "+"))
  writeLines(sprintf('chr1\ttest\texon\t%d\t%d\t.\t%s\t.\tgene_id "%s"; transcript_id "%s";',
                     exons$start, exons$end, exons$strand, exons$gene, exons$tx), gtf)
  pair <- function(name, first, second, nh = 1L, secondary = FALSE, mapq = 60L, minus = FALSE) {
    flags <- if (minus) c(83L, 163L) else c(99L, 147L)
    if (secondary) flags <- flags + 256L
    c(sprintf("%s\t%d\tchr1\t%d\t%d\t20M\t=\t%d\t0\t%s\t%s\tNH:i:%d",
              name, flags[1L], first, mapq, second, strrep("A", 20), strrep("I", 20), nh),
      sprintf("%s\t%d\tchr1\t%d\t%d\t20M\t=\t%d\t0\t%s\t%s\tNH:i:%d",
              name, flags[2L], second, mapq, first, strrep("A", 20), strrep("I", 20), nh))
  }
  records <- unlist(c(lapply(1:3, function(i) pair(paste0("g1_", i), 110 + i, 210 + i)),
                      lapply(1:2, function(i) pair(paste0("g2_", i), 420 + i, 460 + i, minus = TRUE)),
                      list(pair("g3_1", 1010, 1060), pair("multi", 115, 215, nh = 2L),
                           pair("multi", 425, 465, nh = 2L, secondary = TRUE, minus = TRUE),
                           pair("low_mapq", 116, 216, mapq = 5L),
                           pair("secondary_unique", 1016, 1066, secondary = TRUE))))
  sam <- file.path(work, "reads.sam")
  writeLines(c("@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:chr1\tLN:2000", records), sam)
  bams <- file.path(work, c("sample_A.bam", "sample_B.bam"))
  for (bam in bams) stopifnot(system2(samtools, c("sort", "-o", shQuote(bam), shQuote(sam))) == 0L)
  count <- function(label, extra = "--primary", quality = "10", strand = "0", threads = "1", paired = TRUE) {
    output <- file.path(work, paste0(label, ".txt"))
    log <- paste0(output, ".log")
    options <- c("-T", threads, "-t", "exon", "-g", "gene_id", "-Q", quality, "-s", strand,
                 "-p", if (paired) "--countReadPairs", extra, "-a", gtf, "-o", output, bams)
    status <- suppressWarnings(system2(feature_counts, shQuote(options), stdout = log, stderr = log))
    if (status != 0L) stop(paste(readLines(log, warn = FALSE), collapse = "\n"))
    table <- read.delim(output, comment.char = "#", check.names = FALSE)
    table <- table[match(c("g1", "g2", "zero", "g3"), table$Geneid), ]
    summary <- read.delim(paste0(output, ".summary"), check.names = FALSE)
    stopifnot(identical(names(table)[7:8], bams), identical(names(summary)[2:3], bams),
              identical(as.integer(table$Length), c(100L, 200L, 100L, 100L)))
    list(counts = as.matrix(table[, 7:8]), summary = summary)
  }
  expected <- c(3L, 2L, 0L, 1L)
  standard <- count("book_default")
  stopifnot(all(standard$counts[, 1L] == expected), all(standard$counts[, 2L] == expected),
            all(standard$summary[standard$summary$Status == "Assigned", 2:3] == 6L))
  stopifnot(identical(standard$counts, count("eight_threads", threads = "8")$counts),
            all(count("mapq_zero", quality = "0")$counts[, 1L] == c(4L, 2L, 0L, 1L)),
            all(count("include_multi", extra = c("--primary", "-M"))$counts[, 1L] == c(4L, 2L, 0L, 1L)),
            all(count("include_secondary", extra = character())$counts[, 1L] == c(3L, 2L, 0L, 2L)),
            all(count("multi_and_secondary", extra = "-M")$counts[, 1L] == c(4L, 3L, 0L, 2L)),
            all(count("strand_forward", strand = "1")$counts[, 1L] == expected),
            all(count("strand_reverse", strand = "2")$counts == 0),
            all(count("reads_instead_of_pairs", paired = FALSE)$counts[, 1L] == 2L * expected))
  cat("[PASS] Real CLI featureCounts: two BAMs once, six fragments per sample, exon unions, 1/8 threads, MAPQ, primary/NH=2, strand 0/1/2, explicit countReadPairs.\n")
  # 小染色体两种索引均可；长染色体超出 BAI 2^29 范围时 CSI 成功，BAI 原生失败。
  for (format in c("bai", "csi")) {
    index <- paste0(bams[1L], ".", format)
    stopifnot(system2(samtools, c("index", if (format == "csi") "-c", shQuote(bams[1L]), shQuote(index))) == 0L,
              file.exists(index))
  }
  long_sam <- file.path(work, "long.sam")
  long_bam <- file.path(work, "long.bam")
  writeLines(c("@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:chr1\tLN:621382090", pair("long", 536953835L, 536953895L)), long_sam)
  stopifnot(system2(samtools, c("sort", "-o", shQuote(long_bam), shQuote(long_sam))) == 0L)
  status <- suppressWarnings(system2(samtools, c("index", shQuote(long_bam)), stdout = TRUE, stderr = TRUE))
  stopifnot(!is.null(attr(status, "status")), attr(status, "status") != 0L,
            any(grepl("cannot be stored in a bai index", status)),
            system2(samtools, c("index", "-c", shQuote(long_bam))) == 0L,
            file.exists(paste0(long_bam, ".csi")))
  cat("[PASS] Real samtools: BAI/CSI on short chromosomes; 621382090-bp reference native BAI failure and CSI success.\n")
}
main()
