# Tests use genuine release genotypes and algebraically equivalent representations.
source("R/analysis.R")
x <- read_inputs("data/fto.vcf.gz","data/samples.panel")
cfg <- dget("config.R")
n <- 0L
check <- function(v) {stopifnot(isTRUE(v));n <<- n+1L}
fails <- function(expr) inherits(tryCatch({force(expr);NULL},error=identity),"error")
check(nrow(x$h1)==2504 && ncol(x$h1)==10)
check(identical(x$panel$sample,rownames(x$h1)))
check(!anyNA(x$h1) && !anyNA(x$h2))
check(all(x$h1 %in% 0:1) && all(x$h2 %in% 0:1))
check(length(unique(x$panel$pop))==26)
check(setequal(unique(x$panel$super_pop),c("AFR","AMR","EAS","EUR","SAS")))
a <- "rs9939609";b <- "rs1421085"
c <- subject_counts(x$h1,x$h2,a,b)$counts
check(all(rowSums(c)==2))
ld <- ld_from_counts(colSums(c))
direct <- cor(c(x$h1[,a],x$h2[,a]),c(x$h1[,b],x$h2[,b]))^2
check(abs(ld$r2-direct)<1e-12)
reverse <- ld_from_counts(colSums(subject_counts(x$h1,x$h2,b,a)$counts))
check(abs(ld$r2-reverse$r2)<1e-12 && abs(ld$D-reverse$D)<1e-12)
# Switching REF/ALT coding of a real marker preserves r-squared and reverses D.
h1 <- x$h1;h2 <- x$h2
h1[,a] <- 1-h1[,a];h2[,a] <- 1-h2[,a]
flipped <- ld_from_counts(colSums(subject_counts(h1,h2,a,b)$counts))
check(abs(ld$r2-flipped$r2)<1e-12 && abs(ld$D+flipped$D)<1e-12)
swapped <- subject_counts(x$h2,x$h1,a,b)$counts
check(identical(c,swapped))
check(fails(ld_from_counts(c(-1,2,3,4))))
check(fails(ld_from_counts(c(0,0,0,0))))
monomorphic <- ld_from_counts(c(sum(c),0,0,0))
check(is.na(monomorphic$r2))
pairs <- do.call(rbind,lapply(c("super_pop","pop","pooled"),function(z) pair_table(x,z,cfg)))
check(nrow(pairs)==1440)
check(all(pairs$hap00+pairs$hap01+pairs$hap10+pairs$hap11==2*pairs$n_individuals))
check(all(pairs$r2>=0 & pairs$r2<=1+1e-12,na.rm=TRUE))
mix <- mixture_decomposition(pairs,a)
check(all(abs(mix$residual)<1e-12))
check(sum(table(x$panel$super_pop))==2504)
bad <- x$h1;bad[1,a] <- NA
complete <- subject_counts(bad,x$h2,a,b)
check(nrow(complete$counts)==2503 && !complete$complete[1])
cat(n,"analytical checks passed using genuine reference genotypes.\n")
