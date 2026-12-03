####################################################################
##  FCM_predict_WATL.R  --  classify QC'd events with the saved model
##  Adapted from the Bowman Lab flow_cytometry_scripts pipeline.
##
##  WHAT THIS DOES
##    Loads WATL_SG.som.Rdata (from FCM_Model_WATL.R), assigns every event
##    in each <sample>.qc.csv to a cluster, and counts cells
##  RUN FCM_Model_WATL.R FIRST.
####################################################################

library(kohonen)
library(openxlsx)

work.path <- '/Users/skoog/Desktop/WATL_FCM/fcm_output/'   # same as the model script
output    <- 'WATL_SG'

cell.clusters <- NULL      # NULL = automatic: SYBR-bright clusters (centroid log10 GRN-B > 2.2)
                           # below the large-particle cluster (centroid log10 SSC < 3).
                           # Or set by hand, e.g. c(5, 6), after checking the cluster PDFs.
vol.mL <- 0.0144           # acquired volume: 0.24 uL/s x 60 s -- CHECK instrument flow rate

## Counting-bead gate, log10 scale (beads are excluded from cell counts)
FSC.beads <- c(3.75, 4.15)
SSC.beads <- c(3.0, 3.45)
GRN.beads <- c(3.65, 4.1)

model.file <- file.path(work.path, paste0(output, '.som.Rdata'))
if (!file.exists(model.file)) stop('Model not found: ', model.file, ' -- run FCM_Model_WATL.R first')
load(model.file)   # som.model, som.cluster, k, seed, params, fig.sample, fig.raw
codes <- som.model$codes[[1]]
sample.info <- read.csv(file.path(work.path, paste0(output, '.sample_info.csv')), stringsAsFactors = FALSE)

## which clusters are cells? 
cent <- t(sapply(1:k, function(c) colMeans(codes[som.cluster == c, , drop = FALSE])))
if (is.null(cell.clusters)) cell.clusters <- which(cent[, 3] > 2.2 & cent[, 2] < 3)
cat('Cell clusters:', cell.clusters, '\n')

nearest.node <- function(X, chunk = 50000) {          # exact nearest SOM node per event
  c2 <- rowSums(codes^2); out <- integer(nrow(X))
  for (i in seq(1, nrow(X), by = chunk)) {
    j <- i:min(i + chunk - 1, nrow(X))
    d <- sweep(-2 * X[j, , drop = FALSE] %*% t(codes), 2, c2, '+')
    out[j] <- max.col(-d, ties.method = 'first')
  }
  out
}
is.bead <- function(L) {
  L[, 1] > FSC.beads[1] & L[, 1] < FSC.beads[2] &
  L[, 2] > SSC.beads[1] & L[, 2] < SSC.beads[2] &
  L[, 3] > GRN.beads[1] & L[, 3] < GRN.beads[2]
}
read.qc <- function(sid) log10(as.matrix(read.csv(file.path(work.path, paste0(sid, '.qc.csv')))))

## site code -> lake and season
sites <- read.csv(text = '
code,lake,season
C1,Lake Brown,wet
F1,Yellow Lake,wet
F3,Crusty Lake,wet
F5,Lake Koorkoordine,wet
F6D,Koorkoordine South,wet
F6E,Koorkoordine South (across road),wet
F8,Lake Gounter,wet
F9,Twin Lake West,wet
F10,Twin Lake East,wet
F11,Gastropod East,wet
F12,Gastropod West,wet
F13,Lake Warden,wet
F14,Pink Lake,wet
F15,Source River,wet
F17,White Sands,wet
F18,Dundas North,wet
F19,Sunrise Hill,wet
F20,Weird Veg,wet
F21,Hobby Lake,wet
B1,Anderson Lake,wet
B2,Camel Lake,wet
B3,Cranbrook Pink Lake,wet
B4,Jebarjup Swan Lake,wet
B5,Balicup Lake,wet
B6,Racecourse Lake,wet
B7,Tom South Lake,wet
B8,Lake Clifton,wet
S1,Lake Campion,wet
S2,Lake Campion complex South,wet
S3,Lake Campion complex North,wet
S4,Doodlakine complex,wet
S6,Bullfinch complex East,wet
S7,Lake Koorkoordine,wet
S8,Yellowdine Lake,wet
S9,Yellow Lake,wet
N1,Yellow Lake,dry
N2,Crusty Lake,dry
N3A,Lake Gounter 1,dry
N3B,Lake Gounter 2,dry
N3C,Lake Gounter 3,dry
N4,Red Lake,dry
N5,Gastropod West,dry
N7A,Twin Lake West 1,dry
N7B,Twin Lake West 2,dry
N8,Twin Lake East,dry
N9,Sunrise Hill,dry
N10,Hobby Lake,dry
N11,Pink Lake,dry
N12,Lake Warden,dry
N13,Lake Gore,dry
N14,Lake Ellery,dry
N15,No Name Lake,dry
GW01,GW01,dry
GW02,GW02,dry
GW03,GW03,dry', stringsAsFactors = FALSE, strip.white = TRUE)

site.code <- function(sid) {
  m <- regmatches(sid, regexec('^[0-9]{8}-([A-Z0-9]+)-FC[0-9]', sid))[[1]]
  if (length(m) == 2) return(m[2])                       # 2024 names
  tok <- strsplit(sid, '_', fixed = TRUE)[[1]]           # 2022 names
  hit <- tok[tok %in% sites$code]
  if (length(hit) != 1) stop('no unique site code in ', sid)
  hit
}

##  Classify every sample and tally
rows <- list()
for (i in seq_len(nrow(sample.info))) {
  sid <- sample.info$sample_id[i]
  L <- read.qc(sid)
  cl <- som.cluster[nearest.node(L)]
  bead <- is.bead(L)
  cells <- sum(cl %in% cell.clusters & !bead)
  code <- site.code(sid)
  rows[[i]] <- data.frame(
    sample_id = sid, year = sample.info$year[i], site_code = code,
    lake = sites$lake[sites$code == code], season = sites$season[sites$code == code],
    is_blank = grepl('_blank$', sid), well = sample.info$well[i],
    raw_events = sample.info$raw_events[i], qc_events = nrow(L),
    bead_events = sum(bead), cell_events = cells,
    t(setNames(tabulate(cl, nbins = k), paste0('cluster', 1:k, '_events'))),
    cells_per_mL_acquired = cells / vol.mL,
    dilution_factor = sample.info$dilution_factor[i],
    cells_per_mL_sample = cells / vol.mL * sample.info$dilution_factor[i],
    check.names = FALSE)
}
tally <- do.call(rbind, rows)

## matched blank: 2022 '<sample>_blank'; 2024 replicates FC1-3 share the FC3 blank
tally$matched_blank <- sapply(tally$sample_id, function(sid) {
  if (grepl('_blank$', sid)) return(NA)
  cand <- paste0(sid, '_blank')
  if (grepl('-FC[0-9]-SG$', sid)) cand <- c(cand, sub('-FC[0-9]-SG$', '-FC3-SG_blank', sid))
  hit <- cand[cand %in% tally$sample_id]
  if (length(hit)) hit[1] else NA
})
tally$blank_cells_per_mL <- tally$cells_per_mL_sample[match(tally$matched_blank, tally$sample_id)]
tally$cells_per_mL_blank_corrected <- pmax(tally$cells_per_mL_sample - tally$blank_cells_per_mL, 0)
tally <- tally[order(tally$year, tally$is_blank, tally$sample_id), ]

write.csv(tally, file.path(work.path, 'WATL_SYBR_cell_counts.csv'), row.names = FALSE)
wb <- createWorkbook(); addWorksheet(wb, 'cell_counts')
modifyBaseFont(wb, fontSize = 10, fontName = 'Arial')
writeData(wb, 'cell_counts', tally, withFilter = TRUE,
          headerStyle = createStyle(fontName = 'Arial', textDecoration = 'bold'))
freezePane(wb, 'cell_counts', firstRow = TRUE, firstCol = TRUE)
setColWidths(wb, 'cell_counts', cols = seq_along(tally), widths = 'auto')
saveWorkbook(wb, file.path(work.path, 'WATL_SYBR_cell_counts.xlsx'), overwrite = TRUE)

##  Gating figure
cols <- rep('#BBBBBB', k)
cols[setdiff(1:k, cell.clusters)] <- c('#BBBBBB', '#9E9E9E', '#7F7F7F', '#8C6D31')[seq_len(k - length(cell.clusters))]
cols[cell.clusters] <- c('#2C7FB8', '#D7301F', '#41AB5D')[seq_along(cell.clusters)]
ylab <- 'log10 SYBR Green I (GRN-B)'

dens.plot <- function(x, y, xlab, main) {
  plot(x, y, pch = 16, cex = 0.15,
       col = densCols(x, y, colramp = colorRampPalette(c('#2B1B6B', '#2C7FB8', '#41B6C4', '#A1DAB4', '#FFFF8C', '#FD8D3C', '#D7301F'))),
       xlim = c(-3, 5), ylim = c(1.2, 5.1), xlab = xlab, ylab = ylab, main = main, las = 1)
}

draw.fig <- function() {
  par(mfrow = c(2, 4), mar = c(3.2, 3.4, 3.2, 0.6), mgp = c(2.1, 0.6, 0), cex.main = 0.8, font.main = 1)
  panel <- 0
  lab <- function() { panel <<- panel + 1
    mtext(letters[panel], side = 3, line = 1.6, adj = -0.28, font = 2, cex = 0.9) }
  for (sid in c(fig.sample, paste0(fig.sample, '_blank'))) {
    tag <- if (grepl('_blank$', sid)) 'Matched blank' else 'Sample'
    Lp <- log10(fig.raw[[sid]]); L <- read.qc(sid)
    cl <- som.cluster[nearest.node(L)]; bead <- is.bead(L)
    dens.plot(Lp[, 2], Lp[, 3], 'log10 SSC', sprintf('%s: all events > 0\n(n = %s)', tag, format(nrow(Lp), big.mark = ','))); lab()
    dens.plot(Lp[, 1], Lp[, 3], 'log10 FSC', sprintf('QC: log10 FSC > 0, SSC > -1,\nGRN-B > -1 (n = %s)', format(nrow(L), big.mark = ','))); lab()
    abline(v = 0, lty = 2)
    dens.plot(L[, 1], L[, 3], 'log10 FSC', sprintf('Counting beads\n(n = %d)', sum(bead))); lab()
    rect(FSC.beads[1], GRN.beads[1], FSC.beads[2], GRN.beads[2], border = '#C9A227', lwd = 1.5)
    pcol <- cols[cl]; pcol[bead] <- '#C9A227'
    o <- order(cl %in% cell.clusters & !bead)
    plot(L[o, 2], L[o, 3], pch = 16, cex = 0.15, col = pcol[o], xlim = c(-3, 5), ylim = c(1.2, 5.1),
         xlab = 'log10 SSC', ylab = ylab, las = 1,
         main = sprintf('SOM + k-means (k = %d)\ncells (%s): n = %s, %.1f%%', k, paste(cell.clusters, collapse = '+'),
                        format(sum(cl %in% cell.clusters & !bead), big.mark = ','), 100 * mean(cl %in% cell.clusters & !bead))); lab()
    if (tag != 'Sample') legend('topleft', legend = c(paste('cluster', 1:k), 'beads (excluded)'),
                                col = c(cols, '#C9A227'), pch = 16, cex = 0.65, bty = 'n')
  }
}
svg(file.path(work.path, 'WATL_FCM_gating_strategy.svg'), width = 7.2, height = 4.2, family = 'Arial')
draw.fig(); invisible(dev.off())
png(file.path(work.path, 'WATL_FCM_gating_strategy.png'), width = 7.2, height = 4.2, units = 'in',
    res = 600, family = 'Arial', type = 'cairo')
draw.fig(); invisible(dev.off())

cat('\nDONE. Samples:', sum(!tally$is_blank), ' Blanks:', sum(tally$is_blank),
    '\nMedian cells/mL (samples, x dilution):', format(median(tally$cells_per_mL_sample[!tally$is_blank]), big.mark = ','),
    '\nOutputs in', work.path, '\n')
