#!/usr/bin/env Rscript
# Execute from the project directory. A receipt is published only after validation.
args <- commandArgs(trailingOnly=TRUE)
if (any(!args %in% c("--dry-run","--force"))) stop("Unknown workflow option")
options(stringsAsFactors=FALSE,digits=17,warn=2)
source("R/analysis.R")
cfg <- dget("config.R")
if (cfg$bootstrap<100 || cfg$bootstrap!=as.integer(cfg$bootstrap) ||
    !is.finite(cfg$tag_threshold) || cfg$tag_threshold<=0 || cfg$tag_threshold>1)
  stop("Invalid configuration")
inputs <- c("run_pipeline.R","R/analysis.R","config.R","data/fto.vcf.gz",
            "data/samples.panel","data/provenance.json","data/integrity.csv")
expected <- read.csv("data/integrity.csv")
if (!identical(unname(tools::md5sum(file.path("data",expected$file))),expected$md5))
  stop("Source input integrity mismatch")
identity <- data.frame(file=inputs,md5=unname(tools::md5sum(inputs)))
x <- read_inputs("data/fto.vcf.gz","data/samples.panel")
if (!cfg$anchor %in% colnames(x$h1)) stop("Anchor absent")
cat("Plan: verify source -> phase/sample checks -> stratified LD -> paired bootstrap -> mixture audit -> report.\n")
if ("--dry-run" %in% args) {
  cat("Read-only plan passed; no outputs written.\n")
} else {
  outputs <- c("variant_qc.csv","sample_counts.csv","pairwise_ld.csv","anchor_intervals.csv",
               "mixture_decomposition.csv","tag_summary.csv","analysis.svg",
               "STAKEHOLDER_REPORT.md","sessionInfo.txt")
  receipt <- "outputs/receipt.csv"
  paths <- file.path("outputs",outputs)
  make_receipt <- function() rbind(identity,data.frame(file=paths,md5=unname(tools::md5sum(paths))))
  cache <- file.exists(receipt) && all(file.exists(paths)) &&
    identical(read.csv(receipt),make_receipt())
  if (cache && !"--force" %in% args) {
    cat("Matching input/code and declared-output hashes verified; reused outputs.\n")
  } else {
    if (dir.exists("outputs") && length(list.files("outputs")) && !"--force" %in% args)
      stop("Stale or unverified outputs; inspect and use --force")
    if (anyNA(x$h1) || anyNA(x$h2)) stop("This analysis requires the verified complete marker panel")
    pairs <- do.call(rbind,lapply(c("super_pop","pop","pooled"),function(level) pair_table(x,level,cfg)))
    boot <- anchor_bootstrap(x,cfg)
    mixture <- mixture_decomposition(pairs,cfg$anchor)
    if (any(abs(mixture$residual)>1e-12) || any(pairs$r2 < -1e-12 | pairs$r2 > 1+1e-12,na.rm=TRUE) ||
        any(abs(pairs$Dprime)>1+1e-12,na.rm=TRUE)) stop("LD invariants failed")
    qc <- data.frame(marker=x$variants$ID,chromosome=x$variants$CHROM,
      position_GRCh37=x$variants$POS,REF=x$variants$REF,ALT=x$variants$ALT,
      missing_alleles=colSums(is.na(x$h1))+colSums(is.na(x$h2)),
      ALT_count=colSums(x$h1)+colSums(x$h2))
    counts <- aggregate(rep(1L,nrow(x$panel)),x$panel[c("super_pop","pop")],sum)
    names(counts)[3] <- "n_samples"
    summary <- aggregate(cbind(tag_point,tag_lower)~group,boot,sum)
    names(summary)[2:3] <- c("markers_point_r2_ge_threshold","markers_lower_bound_ge_threshold")
    dir.create("outputs",showWarnings=FALSE)
    stage <- tempfile(".stage-",tmpdir=".")
    dir.create(stage)
    for (name in c("variant_qc","sample_counts","pairwise_ld","anchor_intervals","mixture_decomposition","tag_summary")) {
      data <- switch(name,variant_qc=qc,sample_counts=counts,pairwise_ld=pairs,
                     anchor_intervals=boot,mixture_decomposition=mixture,tag_summary=summary)
      write.csv(data,file.path(stage,paste0(name,".csv")),row.names=FALSE)
    }
    svg(file.path(stage,"analysis.svg"),width=12,height=9,pointsize=11)
    par(mfrow=c(2,3),mar=c(6,5,3,1),oma=c(2,0,1,0))
    marker <- colnames(x$h1)
    for (g in sort(unique(x$panel$super_pop))) {
      z <- pairs[pairs$level=="super_pop" & pairs$group==g,]
      mat <- diag(1,length(marker));dimnames(mat)<-list(marker,marker)
      for (i in seq_len(nrow(z))) mat[z$marker_a[i],z$marker_b[i]] <- mat[z$marker_b[i],z$marker_a[i]] <- z$r2[i]
      image(seq_along(marker),seq_along(marker),mat,zlim=c(0,1),
            col=hcl.colors(50,"YlOrRd",rev=TRUE),axes=FALSE,xlab="",ylab="",
            main=paste(g,"haplotype r-squared"))
      axis(1,at=seq_along(marker),labels=marker,las=2,cex.axis=.62)
      axis(2,at=seq_along(marker),labels=marker,las=2,cex.axis=.62)
      box()
    }
    z <- boot[boot$marker=="rs1421085",]
    j <- seq_len(nrow(z))
    plot(j,z$r2,ylim=c(0,1),xaxt="n",xlab="",ylab="r-squared with rs9939609",
         main="rs1421085: paired-person intervals",pch=19,col="#126778")
    segments(j,z$r2_low,j,z$r2_high,col="#126778",lwd=2)
    axis(1,at=j,labels=z$group)
    abline(h=cfg$tag_threshold,lty=2,col="#b65f23")
    mtext("ALT-coded phased haplotypes | GRCh37 | r-squared scale 0 to 1 | reference-data analysis",
          side=1,outer=TRUE,line=.5,cex=.8)
    dev.off()
    report <- c("# Project 18 stakeholder report","",
      "Ten selected FTO SNVs were compared across 2,504 public reference samples.",
      "LD describes allele co-inheritance; it does not estimate a person's BMI or disease risk.","",
      "| Source super-population label | Point r-squared >= 0.8 | Bootstrap lower bound >= 0.8 |",
      "| --- | ---: | ---: |",
      vapply(seq_len(nrow(summary)),function(i) sprintf("| %s | %s | %s |",
        summary$group[i],summary[i,2],summary[i,3]),character(1)),"",
      "Counts refer to nine candidates relative to rs9939609 within this selected panel only.",
      "Population-specific structure and uncertainty prevent treating one tag set as universal.",
      "Reference labels summarize sampled populations; they are not individual ancestry diagnoses.",
      "Decision: use an ancestry-appropriate LD reference and verify the exact assembly and alleles",
      "before downstream GWAS interpretation. No causal, clinical or predictive claim was made.")
    writeLines(report,file.path(stage,"STAKEHOLDER_REPORT.md"))
    writeLines(sub("[[:blank:]]+$", "", capture.output(sessionInfo())),file.path(stage,"sessionInfo.txt"))
    if (file.exists(receipt)) unlink(receipt)
    for (name in outputs) {
      path <- file.path("outputs",name)
      if (file.exists(path)) unlink(path)
      if (!file.rename(file.path(stage,name),path)) stop("Output publication failed")
    }
    unlink(stage,recursive=TRUE)
    write.csv(make_receipt(),receipt,row.names=FALSE)
    cat("Executed and validated LD analysis.\n")
    print(summary,row.names=FALSE)
    print(boot[boot$marker=="rs1421085",],row.names=FALSE)
  }
}
