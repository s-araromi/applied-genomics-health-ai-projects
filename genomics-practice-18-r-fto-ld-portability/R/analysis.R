# Base-R phased-haplotype analysis. ALT is the VCF alternate allele, not a risk allele.
read_inputs <- function(vcf_path, panel_path) {
  con <- gzfile(vcf_path, "rt")
  on.exit(close(con))
  lines <- readLines(con)
  header <- which(startsWith(lines, "#CHROM"))
  if (length(header) != 1) stop("VCF header missing or ambiguous")
  v <- read.delim(text = paste(lines[header:length(lines)], collapse = "\n"),
                  check.names = FALSE, comment.char = "", quote = "")
  names(v)[1] <- "CHROM"
  if (nrow(v) != 10 || anyDuplicated(v$ID) || any(v$CHROM != 16) ||
      any(v$FILTER != "PASS") || any(v$FORMAT != "GT") ||
      any(!v$REF %in% c("A","C","G","T")) || any(!v$ALT %in% c("A","C","G","T")))
    stop("Unexpected variant schema or unqualified variant")
  gt <- t(as.matrix(v[, 10:ncol(v)]))
  if (any(!grepl("^[01.]\\|[01.]$", gt))) stop("Non-biallelic or unphased genotype")
  h1 <- matrix(suppressWarnings(as.integer(sub("\\|.*", "", gt))), nrow = nrow(gt),
               dimnames = dimnames(gt))
  h2 <- matrix(suppressWarnings(as.integer(sub(".*\\|", "", gt))), nrow = nrow(gt),
               dimnames = dimnames(gt))
  colnames(h1) <- colnames(h2) <- v$ID
  p <- read.delim(panel_path, check.names = FALSE)
  if (anyDuplicated(p$sample) || !setequal(rownames(gt), p$sample) || nrow(gt) != 2504)
    stop("Panel and genotype samples do not match exactly")
  p <- p[match(rownames(gt), p$sample), c("sample","pop","super_pop","gender")]
  if (anyNA(p) || !setequal(p$super_pop,c("AFR","AMR","EAS","EUR","SAS")))
    stop("Invalid source group labels")
  list(variants = v[, 1:9], h1 = h1, h2 = h2, panel = p)
}

ld_from_counts <- function(counts) {
  # Columns 00,01,10,11 encode REF/ALT at the first and second marker.
  if (is.null(dim(counts))) counts <- matrix(counts,nrow=1)
  if (ncol(counts)!=4 || any(!is.finite(counts)) || any(counts<0) || any(rowSums(counts)<=0))
    stop("Invalid haplotype counts")
  f <- counts / rowSums(counts)
  pa <- f[,3]+f[,4]
  pb <- f[,2]+f[,4]
  d <- f[,4]-pa*pb
  denominator <- pa*(1-pa)*pb*(1-pb)
  dmax <- ifelse(d>=0,pmin(pa*(1-pb),(1-pa)*pb),pmin(pa*pb,(1-pa)*(1-pb)))
  r2 <- ifelse(denominator>0,d^2/denominator,NA_real_)
  dp <- ifelse(dmax>0,d/dmax,NA_real_)
  data.frame(p_alt_a=pa,p_alt_b=pb,D=d,Dprime=dp,r2=r2)
}

subject_counts <- function(h1,h2,a,b) {
  complete <- !is.na(h1[,a]) & !is.na(h1[,b]) & !is.na(h2[,a]) & !is.na(h2[,b])
  one <- 2*h1[complete,a]+h1[complete,b]+1L
  two <- 2*h2[complete,a]+h2[complete,b]+1L
  counts <- vapply(1:4,function(k) as.integer(one==k)+as.integer(two==k),integer(sum(complete)))
  if (is.null(dim(counts))) counts <- matrix(counts,ncol=4)
  list(counts=counts, complete=complete)
}

pair_table <- function(input, level, cfg) {
  labels <- if (level=="pooled") rep("ALL", nrow(input$h1)) else input$panel[[level]]
  pairs <- combn(colnames(input$h1),2,simplify=FALSE)
  rows <- list()
  for (group in sort(unique(labels))) {
    idx <- which(labels==group)
    for (pair in pairs) {
      c <- subject_counts(input$h1[idx,,drop=FALSE],input$h2[idx,,drop=FALSE],pair[1],pair[2])
      count <- colSums(c$counts)
      ld <- ld_from_counts(count)
      rows[[length(rows)+1L]] <- cbind(data.frame(level=level,group=group,
        marker_a=pair[1],marker_b=pair[2],n_individuals=nrow(c$counts),
        hap00=count[1],hap01=count[2],hap10=count[3],hap11=count[4]),ld)
    }
  }
  do.call(rbind,rows)
}

anchor_bootstrap <- function(input,cfg) {
  set.seed(cfg$seed)
  anchor <- cfg$anchor
  others <- setdiff(colnames(input$h1),anchor)
  rows <- list()
  for (group in sort(unique(input$panel$super_pop))) {
    idx <- which(input$panel$super_pop==group)
    for (other in others) {
      c <- subject_counts(input$h1[idx,,drop=FALSE],input$h2[idx,,drop=FALSE],anchor,other)
      n <- nrow(c$counts)
      # Empirical paired-person resampling: each draw reuses both haplotypes
      # of each selected released sample. It does not create new genotypes.
      weights <- t(rmultinom(cfg$bootstrap,n,rep(1/n,n)))
      samples <- ld_from_counts(weights %*% c$counts)
      point <- ld_from_counts(colSums(c$counts))
      finite <- is.finite(samples$r2)
      limits <- quantile(samples$r2[finite],c(.025,.975),names=FALSE)
      rows[[length(rows)+1L]] <- data.frame(group=group,anchor=anchor,marker=other,
        n_individuals=n,r2=point$r2,Dprime=point$Dprime,
        r2_low=limits[1],r2_high=limits[2],finite_replicates=sum(finite),
        tag_point=point$r2>=cfg$tag_threshold,tag_lower=limits[1]>=cfg$tag_threshold)
    }
  }
  do.call(rbind,rows)
}

mixture_decomposition <- function(pairs,anchor) {
  rows <- list()
  pooled <- pairs[pairs$level=="pooled",]
  for (other in unique(c(pooled$marker_a,pooled$marker_b))) {
    if (other==anchor) next
    match_pair <- function(d) d[(d$marker_a==anchor & d$marker_b==other) |
                               (d$marker_b==anchor & d$marker_a==other),]
    z <- match_pair(pairs[pairs$level=="super_pop",])
    all <- match_pair(pooled)
    # Use pairwise-complete chromosome weights; no denominator mixing.
    w <- z$n_individuals/sum(z$n_individuals)
    within <- sum(w*z$D)
    between <- sum(w*z$p_alt_a*z$p_alt_b)-sum(w*z$p_alt_a)*sum(w*z$p_alt_b)
    rows[[length(rows)+1L]] <- data.frame(anchor=anchor,marker=other,
      D_pooled=all$D,D_within=within,D_between=between,
      residual=all$D-within-between)
  }
  do.call(rbind,rows)
}
