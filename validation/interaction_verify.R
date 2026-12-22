# Model identifiability and numerical tests for a simulated 2 x 2 experiment.
source("scripts/lib/common.R")
source("scripts/lib/design.R")
source("scripts/lib/gsea_gsva.R")
set.seed(2701)
samples <- expand.grid(time=c("early","late"), genotype=c("A","B"), replicate=1:4,
                       stringsAsFactors=FALSE)
samples$sample_id <- paste0("S", seq_len(nrow(samples)))
samples$condition <- paste(samples$genotype, samples$time, sep="_")
samples$batch <- paste0("b", 1L + samples$replicate %% 2L)
comparisons <- data.frame(contrast_id=c("B_change","A_change","interaction","opposite"), factor="time",
                          numerator="late", denominator="early", by="genotype", at=c("B","A","B","A"),
                          baseline=c("","","A","B"))
cfg <- list(design="~ batch + genotype * time", primary_comparisons="interaction", lfc_shrink=TRUE)
fit <- validate_design(samples, comparisons, cfg)
stopifnot(identical(unname(fit$contrasts_matrix[,3]), c(0,0,0,0,1)),
          all(fit$contrasts_matrix[,3] == fit$contrasts_matrix[,1]-fit$contrasts_matrix[,2]),
          all(fit$contrasts_matrix[,3] == -fit$contrasts_matrix[,4]))
bad <- function(expr) stopifnot(inherits(try(force(expr), silent=TRUE), "try-error"))
bad(validate_design(samples[-which(samples$condition=="A_late"), ], comparisons, cfg))
bad(validate_design(samples, transform(comparisons, by=""), cfg))
bad(validate_design(samples, transform(comparisons, at="bad"), cfg))
bad(validate_design(samples, comparisons, modifyList(cfg, list(primary_comparisons=c("interaction","opposite")))))
bad(validate_design(samples, comparisons, modifyList(cfg, list(design="~ genotype * time * batch"))))
bad(validate_design(samples, comparisons, modifyList(cfg, list(prefilter=list(min_count=-1)))))
values <- matrix(c(0,20,0,21,10,10), ncol=2, byrow=TRUE)
stopifnot(identical(retain_genes(values, fit$prefilter), c(FALSE,TRUE,FALSE)),
          identical(retain_genes(values, list(mode="min_samples",min_count=10,min_samples=2)),
                    c(FALSE,FALSE,TRUE)), all(retain_genes(values, list(mode="none"))))
paired <- transform(samples, subject=paste0(genotype, replicate))
nested <- list(design="~ subject + genotype * time", paired_within="time", biological_unit="subject")
nf <- validate_design(paired, comparisons, nested)
stopifnot(ncol(nf$matrix)==10, all(nf$contrasts_matrix[,3] == nf$contrasts_matrix[,1]-nf$contrasts_matrix[,2]))
bad(validate_design(paired, comparisons, list(design="~ subject + genotype * time")))
bad(validate_design(paired, transform(comparisons, factor="genotype", numerator="A", denominator="B",
                                       by="time", at="late", baseline="early"), nested))

n <- 950L
mu <- matrix(runif(n,80,160), n, nrow(samples))
mu[1:45, samples$condition=="B_late"] <- 950
mu[46:90, samples$condition=="A_late"] <- 950
counts <- matrix(rnbinom(length(mu), mu=mu, size=15), nrow=n,
                 dimnames=list(paste0("g",seq_len(n)), samples$sample_id))
counts <- data.frame(gene_id=rownames(counts), counts)
tmp <- tempfile("two factors ")
dir.create(tmp)
write_tsv(counts, file.path(tmp, "counts.tsv"))
write_tsv(comparisons, file.path(tmp,"contrasts.tsv"))
for (kind in c("independent","paired")) {
  s <- if (kind=="paired") paired else samples
  config <- if (kind=="paired") nested else cfg
  expected <- validate_design(s, comparisons, config)
  write_tsv(s, file.path(tmp,"samples.tsv"))
  yaml::write_yaml(list(differential_expression=config), file.path(tmp,"config.yaml"))
  run <- system2(file.path(R.home("bin"),"Rscript"), c("--vanilla", "scripts/run_deseq2.R",
    "--counts", shQuote(file.path(tmp,"counts.tsv")), "--config", shQuote(file.path(tmp,"config.yaml")),
    "--contrasts", shQuote(file.path(tmp,"contrasts.tsv")), "--samples", shQuote(file.path(tmp,"samples.tsv")),
    "--outdir", shQuote(tmp)))
  stopifnot(run==0)
  d <- read.delim(file.path(tmp,"de_results.tsv"))
  eff <- function(id) {
    t <- d[d$contrast_id==id, ]
    t$log2FoldChange[match(counts$gene_id,t$gene_id)]
  }
  delta <- eff("interaction")
  stopifnot(median(delta[1:45]) > 2, median(delta[46:90]) < -2,
            max(abs(delta - (eff("B_change") - eff("A_change")))) < 1e-5,
            max(abs(delta + eff("opposite"))) < 1e-5)
  if (kind=="independent") stopifnot(is.numeric(d$log2FoldChange_shrunk))
  gs <- gsva_inputs(counts,s,comparisons,config,comparisons$contrast_id)
  stopifnot(identical(gs$contrasts,expected$contrasts_matrix))
  y <- matrix(rnorm(40*nrow(s), sd=0.01),40,nrow(s),dimnames=list(paste0("p",1:40),s$sample_id))
  y[1:10, s$condition=="B_late"] <- 2
  tested <- gsva_limma(y,gs$design,gs$contrasts)
  stopifnot(all(tested$interaction$logFC[match(rownames(y)[1:10],tested$interaction$pathway)] > 1.95))
  if (kind == "independent") {
    # Test shrinkage selection and a true zero-row heatmap without suppressing the figure.
    config$lfc_source <- "shrunk"
    config$min_abs_log2fc <- 100
    yaml::write_yaml(list(differential_expression=config, plotting=list(dpi=100)), file.path(tmp,"config.yaml"))
    folder <- file.path(tmp, "no significant")
    path <- file.path(tmp, "contrasts/interaction.tsv")
    neg <- read_tsv(path)
    neg$regulation_shrunk <- ifelse(neg$padj=="NA","untested","not_DEG")
    write_tsv(neg, path)
    prepare <- system2(file.path(R.home("bin"),"Rscript"), c("--vanilla", "scripts/contrast_tables.R",
      "--config", shQuote(file.path(tmp,"config.yaml")), "--samples", shQuote(file.path(tmp,"samples.tsv")),
      "--contrasts", shQuote(file.path(tmp,"contrasts.tsv")), "--id", "interaction",
      "--table", shQuote(path), "--normalized", shQuote(file.path(tmp,"normalized_counts.tsv")),
      "--outdir", shQuote(folder)))
    stopifnot(prepare == 0L)
    paths <- list.files(folder, full.names=TRUE)
    before <- tools::md5sum(paths)
    draw <- system2(file.path(R.home("bin"),"Rscript"), c("--vanilla", "scripts/de_figures.R",
      "--config", shQuote(file.path(tmp,"config.yaml")), "--id", "interaction",
      "--data", shQuote(file.path(folder,"plot_data.rds")), "--outdir", shQuote(folder)))
    write_tsv(data.frame(gene_id=neg$gene_id, gene_name=neg$gene_id, source="gene_id"),file.path(tmp,"names.tsv"))
    plan <- list(kind="single", method="gene", contrast="interaction", source="", collection="",
                 count=4, out=folder, table=file.path(folder,"plot_data.rds"), names=file.path(tmp,"names.tsv"))
    volcano <- system2(file.path(R.home("bin"),"Rscript"), c("--vanilla", "scripts/volcano.R",
      "--config", shQuote(file.path(tmp,"config.yaml")), "--plan", shQuote(jsonlite::toJSON(plan,auto_unbox=TRUE))))
    stopifnot(volcano == 0, nrow(read_tsv(file.path(folder,"volcano.labels.tsv")))==0,
              read_tsv(file.path(folder,"volcano.summary.tsv"))$effect_column == "log2FoldChange_shrunk")
    stopifnot(identical(before,tools::md5sum(paths)))
    stopifnot(draw == 0L, all(file.size(file.path(folder,c("heatmap.pdf","volcano.png"))) > 300),
      read.delim(file.path(folder,"summary.tsv"))$lfc_source == "shrunk")
    for (f in c("all.tsv","up.tsv","down.tsv","heatmap.zscore.tsv"))
      stopifnot(length(readLines(file.path(folder,f))) == 1L)
  }
  message("PASS simulated ",kind," DESeq2 and limma differences of changes")
}
