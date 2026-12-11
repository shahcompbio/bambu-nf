#!/usr/bin/env Rscript
library(bambu)
library(optparse)
## load in commandline args
option_list = list(
    make_option("--rds", type="character", default=NULL,
        help="bambu read classes", metavar="character"),
    make_option("--yieldsize", type="character", default="100000",
        help="limits number of reads processed at once", metavar="character"),
    make_option("--NDR", type="numeric", default=NULL,
        help="bambu NDR; modulates FDR", metavar="numeric"),
    make_option("--quant", type="logical", default=TRUE,
        help="whether to run quantification", metavar="logical"),
    make_option("--discovery", type="logical", default=TRUE,
        help="whether to run transcript discovery", metavar="logical"),
    make_option("--ncore", type="numeric", default=1,
        help="number of threads", metavar="numeric"),
    make_option("--ref_genome", type="character", default=NULL,
        help="reference genome", metavar="character"),
    make_option("--ref_gtf", type="character", default=NULL,
        help="reference gtf", metavar="character"),
    make_option("--annotations", type="character", default=NULL,
        help="prebuilt bambu annotations RDS file", metavar="character"),
    make_option("--lowMemory", type="logical", default=TRUE,
        help="low memory mode", metavar="logical"),
    make_option("--returnDistTable", type="logical", default=FALSE,
        help="export read-class distance table and spliced-compatible transcript counts", metavar="logical"),
    make_option("--saveReadClasses", type="logical", default=FALSE,
        help="save Bambu readClass RDS files under rc_out/", metavar="logical")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

# Load prebuilt annotations RDS if provided; otherwise prepare from GTF
if (!is.null(opt$annotations) && nzchar(opt$annotations)) {
    message(sprintf("Loading prebuilt annotations from %s", opt$annotations))
    annotations <- readRDS(opt$annotations)
} else if (!is.null(opt$ref_gtf) && nzchar(opt$ref_gtf)) {
    annotations <- prepareAnnotations(opt$ref_gtf)
} else {
    stop("Either --annotations or --ref_gtf must be provided")
}

# Coerce yieldsize from string ("100000" / "NULL") to numeric or NULL
yieldsize <- if (is.null(opt$yieldsize) || opt$yieldsize == "NULL" || !nzchar(opt$yieldsize)) {
    NULL
} else {
    val <- suppressWarnings(as.numeric(opt$yieldsize))
    if (is.na(val)) {
        stop(sprintf("Invalid --yieldsize value: %s", opt$yieldsize))
    }
    val
}

# Ensure FASTA index exists before wrapping in Rsamtools::FaFile to avoid online BSgenome lookup
if (!file.exists(paste0(opt$ref_genome, ".fai"))) {
    Rsamtools::indexFa(opt$ref_genome)
}
fa.file <- Rsamtools::FaFile(opt$ref_genome)

####################
# prepare a vector of read classes
rds <- strsplit(opt$rds, ",")[[1]]
sprintf("processing %s read classes", length(rds))

rc_out_dir <- NULL
if (isTRUE(opt$saveReadClasses)) {
    rc_out_dir <- "./rc_out"
    dir.create(rc_out_dir, showWarnings = FALSE, recursive = TRUE)
}

## run bambu
se <- bambu(reads = rds, annotations = annotations, ncore = opt$ncore,
    genome = fa.file, NDR = opt$NDR, verbose = TRUE,
    quant = opt$quant, discovery = opt$discovery,
    yieldSize = yieldsize, lowMemory = opt$lowMemory,
    rcOutDir = rc_out_dir, returnDistTable = isTRUE(opt$returnDistTable))
## write outputs to gtf and expression level files
if (opt$quant) {
    writeBambuOutput(se, path = "./")
} else {
    writeToGTF(se, file = "./extended_annotations.gtf")
}

## export distTable.tsv.gz and splicedCompatibleCounts_transcript.txt when requested
if (isTRUE(opt$quant) && isTRUE(opt$returnDistTable)) {
    suppressMessages({
        library(SummarizedExperiment)
        library(S4Vectors)
        library(data.table)
    })
    dt_list <- metadata(se)$distTables
    if (is.null(dt_list) && !is.null(metadata(se)$distTable)) {
        dt_list <- list(metadata(se)$distTable)
    }
    if (!is.null(dt_list) && length(dt_list) >= 1L) {
        dt_raw <- dt_list[[1L]]
        keep_cols <- setdiff(colnames(dt_raw), "eqClassById")
        dt <- as.data.table(as.data.frame(dt_raw[, keep_cols, drop = FALSE]))

        # Attach exact is_spliced from saved readClassSe (robust under both lowMemory=TRUE and FALSE)
        rc_files <- if (!is.null(rc_out_dir)) list.files(rc_out_dir, pattern = "\\.rds$", full.names = TRUE) else character(0)
        if (length(rc_files) == 1L) {
            rc_se <- readRDS(rc_files[1L])
            rc_map <- data.table(
                readClassId = rownames(rc_se),
                is_spliced  = as.integer(elementNROWS(rowRanges(rc_se))) >= 2L
            )
            dt <- merge(dt, rc_map, by = "readClassId", all.x = TRUE, sort = FALSE)
            dt[is.na(is_spliced), is_spliced := !grepl("^rcunspliced", readClassId)]
            rm(rc_se, rc_map)
        } else {
            dt[, is_spliced := !grepl("^rcunspliced", readClassId)]
        }

        fwrite(dt, "./distTable.tsv.gz", sep = "\t")

        dt_spl <- dt[is_spliced == TRUE & compatible == TRUE]
        if (nrow(dt_spl) > 0L) {
            dt_spl[, n_compat_tx := uniqueN(annotationTxId), by = readClassId]
            dt_spl[, any_known_tx := any(!grepl("^NovelTx", annotationTxId)), by = readClassId]
            agg_any  <- dt_spl[, .(splicedCompatAny = sum(readCount)), by = .(TXNAME = annotationTxId)]
            agg_nov  <- dt_spl[any_known_tx == FALSE, .(splicedCompatNovelOnly = sum(readCount)), by = .(TXNAME = annotationTxId)]
            agg_uniq <- dt_spl[n_compat_tx == 1L, .(splicedCompatUnique = sum(readCount)), by = .(TXNAME = annotationTxId)]
            agg_eq   <- dt_spl[equal == TRUE, .(splicedEqual = sum(readCount)), by = .(TXNAME = annotationTxId)]
        } else {
            empty_dt <- function(col) setNames(data.table(character(0), integer(0)), c("TXNAME", col))
            agg_any  <- empty_dt("splicedCompatAny")
            agg_nov  <- empty_dt("splicedCompatNovelOnly")
            agg_uniq <- empty_dt("splicedCompatUnique")
            agg_eq   <- empty_dt("splicedEqual")
        }

        tx_out <- data.table(
            TXNAME = rownames(se),
            GENEID = as.character(rowData(se)$GENEID)
        )
        for (a in list(agg_any, agg_nov, agg_uniq, agg_eq)) {
            tx_out <- merge(tx_out, a, by = "TXNAME", all.x = TRUE, sort = FALSE)
        }
        for (col in c("splicedCompatAny", "splicedCompatNovelOnly", "splicedCompatUnique", "splicedEqual")) {
            tx_out[is.na(get(col)), (col) := 0L]
        }
        fwrite(tx_out, "./splicedCompatibleCounts_transcript.txt", sep = "\t")
        message(sprintf(
            "Wrote distTable.tsv.gz (%d rows) and splicedCompatibleCounts_transcript.txt (%d tx with splicedCompatAny>=1)",
            nrow(dt), sum(tx_out$splicedCompatAny >= 1L)
        ))
    }
}

## let's also save the summarized experiment object to play with later ...
save(se, file = "./se.RData")
