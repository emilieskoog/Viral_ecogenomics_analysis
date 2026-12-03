####################################################################
##  FCM_Model_WATL.R  --  WATL SYBR Green: QC + SOM/k-means model
##  Adapted from the Bowman Lab flow_cytometry_scripts pipeline.
##
##  WHAT THIS DOES
##    1. Reads every sample in both FCS files, runs QC, writes one <sample>.qc.csv per sample.
##    2. Trains a seeded self-organising map (SOM) on 2,000 events per
##       sample and clusters the SOM nodes with k-means.
##    3. Saves the model to WATL_SG.som.Rdata.
##  Then run FCM_predict_WATL.R.
####################################################################

# install.packages(c("kohonen", "openxlsx"))
library(kohonen)

## ===========================  CONFIG  ============================
fcs.files <- c('2022' = '/Users/skoog/Desktop/WATL_FCM/WATL22_SG_FCM.fcs',
               '2024' = '/Users/skoog/Desktop/WATL_FCM/WATL24_SG_FCM.fcs')
work.path <- '/Users/skoog/Desktop/WATL_FCM/fcm_output/'   # all outputs (end with /)
output    <- 'WATL_SG'

seed         <- 20261203
params       <- c('FSC-HLin', 'SSC-HLin', 'GRN-B-HLin')
FSC.llimit   <- 0          # QC lower limits, log10 scale
SSC.llimit   <- -1
GRN.llimit   <- -1
n.per.sample <- 2000       # training events per sample
som.dim      <- 30         # 30 x 30 hexagonal SOM
som.rlen     <- 100        # training epochs
k            <- 6          # final number of clusters
fig.sample   <- '220811_MW_F14_FCM_10d_Brine_A_SG'   # sample shown in gating figure
## =====================  END OF CONFIG  ===========================

if (!all(file.exists(fcs.files))) stop('FCS files not found: ', paste(fcs.files, collapse = ', '))
dir.create(work.path, showWarnings = FALSE, recursive = TRUE)

## ---- read every dataset in a multi-sample Guava FCS 3.0 file -----
read.fcs.all <- function(path) {
  raw <- readBin(path, 'raw', file.info(path)$size)
  out <- list(); off <- 0
  repeat {
    if (off + 58 > length(raw)) break
    hdr <- rawToChar(raw[(off + 1):(off + 58)])
    if (substr(hdr, 1, 3) != 'FCS') break
    num <- function(a, b) as.numeric(trimws(substr(hdr, a, b)))
    ts <- num(11, 18); te <- num(19, 26); ds <- num(27, 34)
    txt   <- rawToChar(raw[(off + ts + 1):(off + te + 1)])
    p     <- strsplit(substring(txt, 2), substr(txt, 1, 1), fixed = TRUE)[[1]]
    n2    <- 2 * (length(p) %/% 2)
    kv    <- setNames(as.list(p[seq(2, n2, 2)]), p[seq(1, n2, 2)])
    if (ds == 0) ds <- as.numeric(trimws(kv[['$BEGINDATA']]))
    npar <- as.integer(kv[['$PAR']]); tot <- as.integer(kv[['$TOT']])
    v <- readBin(raw[(off + ds + 1):(off + ds + tot * npar * 4)], 'numeric',
                 size = 4, n = tot * npar, endian = 'little')
    m <- matrix(v, ncol = npar, byrow = TRUE)
    colnames(m) <- sapply(seq_len(npar), function(i) kv[[paste0('$P', i, 'N')]])
    out[[kv[['GTI$SAMPLEID']]]] <- list(data = m, kv = kv)
    nd <- suppressWarnings(as.numeric(trimws(kv[['$NEXTDATA']])))
    if (is.na(nd) || nd == 0) break
    off <- off + nd
  }
  out
}

## =================================================================
##  PASS 1: QC every sample, write <sample>.qc.csv
## =================================================================
sample.info <- data.frame()
training.events <- NULL
fig.raw <- list()
set.seed(seed)

all.samples <- list()
for (yr in names(fcs.files)) {
  ds <- read.fcs.all(fcs.files[[yr]])
  for (sid in names(ds)) all.samples[[sid]] <- c(ds[[sid]], year = as.integer(yr))
}
all.samples <- all.samples[sort(names(all.samples), method = 'radix')]
cat('Samples read:', length(all.samples), '\n')
if (length(all.samples) != 151) stop('Expected 151 samples, read ', length(all.samples))

for (sid in names(all.samples)) {
  s   <- all.samples[[sid]]
  fcm <- s$data[, params]
  fcm <- fcm[rowSums(fcm > 0) == length(params), , drop = FALSE]   # drop non-positive
  if (sid %in% c(fig.sample, paste0(fig.sample, '_blank'))) fig.raw[[sid]] <- fcm
  n.raw <- nrow(s$data)
  L <- log10(fcm)
  fcm <- fcm[L[, 1] > FSC.llimit & L[, 2] > SSC.llimit & L[, 3] > GRN.llimit, , drop = FALSE]

  ## training events: bead-like events excluded from training only
  L <- log10(fcm)
  tr <- L[!(L[, 2] > 3 & L[, 3] > 3.5), , drop = FALSE]
  training.events <- rbind(training.events, tr[sample.int(nrow(tr), min(n.per.sample, nrow(tr))), , drop = FALSE])

  write.csv(fcm, file.path(work.path, paste0(sid, '.qc.csv')), row.names = FALSE)
  sample.info <- rbind(sample.info, data.frame(
    sample_id = sid, year = s$year, well = s$kv[['$WELLID']],
    dilution_factor = as.numeric(s$kv[['GTI$DILUTIONFACTOR']]),
    raw_events = n.raw, qc_events = nrow(fcm)))
}
write.csv(sample.info, file.path(work.path, paste0(output, '.sample_info.csv')), row.names = FALSE)
cat('Training events:', nrow(training.events), '\n')

## =================================================================
##  PASS 2: train the SOM
## =================================================================
set.seed(seed)
som.model <- som(training.events, grid = somgrid(som.dim, som.dim, 'hexagonal'),
                 rlen = som.rlen, mode = 'batch', keep.data = FALSE)
codes <- som.model$codes[[1]]

## =================================================================
##  PASS 3: k-means on the SOM nodes, k = 2..12 (elbow + cluster maps)
## =================================================================
fit.k <- function(j) {
  set.seed(seed)
  km <- kmeans(codes, centers = j, nstart = 50, iter.max = 100)
  ord <- order(km$centers[, 3])                  # number clusters by SYBR, dimmest = 1
  remap <- integer(j); remap[ord] <- seq_len(j)
  list(cluster = remap[km$cluster], wss = km$tot.withinss)
}
fits <- lapply(2:12, fit.k); names(fits) <- 2:12

pdf(file.path(work.path, paste0(output, '.kmeans_elbow.pdf')), width = 5, height = 5)
plot(2:12, sapply(fits, `[[`, 'wss'), pch = 19, type = 'b',
     xlab = 'k', ylab = 'Within-cluster sum of squares')
invisible(dev.off())

pdf(file.path(work.path, paste0(output, '.cluster_eval.pdf')), width = 6, height = 6)
node <- map(som.model, training.events)$unit.classif
for (j in 4:8) {
  cl <- fits[[as.character(j)]]$cluster[node]
  pal <- hcl.colors(j, 'Spectral', rev = TRUE)
  plot(training.events[, 2], training.events[, 3], pch = '.', col = pal[cl],
       xlab = 'log10 SSC', ylab = 'log10 SYBR Green I (GRN-B)', main = paste('k =', j))
  legend('bottomright', legend = paste('cluster', 1:j), col = pal, pch = 19, cex = 0.7)
}
invisible(dev.off())

## =================================================================
##  PASS 4: save the model
## =================================================================
som.cluster <- fits[[as.character(k)]]$cluster
save(som.model, som.cluster, k, seed, params, fig.sample, fig.raw,
     file = file.path(work.path, paste0(output, '.som.Rdata')))

cent <- t(sapply(1:k, function(c) colMeans(codes[som.cluster == c, , drop = FALSE])))
dimnames(cent) <- list(paste('cluster', 1:k), c('log10 FSC', 'log10 SSC', 'log10 GRN-B'))
cat('\nCluster centroids (k =', k, '):\n'); print(round(cent, 2))
cat('\nDONE. Now run FCM_predict_WATL.R\n')
