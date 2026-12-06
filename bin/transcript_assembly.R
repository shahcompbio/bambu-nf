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
        help="low memory mode", metavar="logical")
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
## run bambu
se <- bambu(reads = rds, annotations = annotations, ncore = opt$ncore,
    genome = fa.file, NDR = opt$NDR, verbose = TRUE,
    quant = opt$quant, discovery = opt$discovery,
    yieldSize = yieldsize, lowMemory = opt$lowMemory)
## write outputs to gtf and expression level files
if (opt$quant) {
    writeBambuOutput(se, path = "./")
} else {
    writeToGTF(se, file = "./extended_annotations.gtf")
}
#
## let's also save the summarized experiment object to play with later ...
save(se, file = "./se.RData")
