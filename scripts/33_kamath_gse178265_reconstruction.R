# 33 | align kamath da umap and donor metadata

data_dir <- "data/Kamath/GSE178265"
prep_dir <- "results/S29/Kamath"
dir.create(prep_dir, recursive = TRUE, showWarnings = FALSE)

barcodes <- read.delim(gzfile(file.path(data_dir, "GSE178265_Homo_bcd.tsv.gz")),
                      header = FALSE, colClasses = "character")[[1]]
stopifnot(length(barcodes) == 434340, !anyNA(barcodes), !anyDuplicated(barcodes))

meta <- read.delim(file.path(data_dir, "METADATA_PD.tsv"), check.names = FALSE)
da <- read.delim(file.path(data_dir, "da_UMAP.tsv"), check.names = FALSE)

# remove the Single Cell Portal TYPE row
meta <- meta[!is.na(meta$NAME) & meta$NAME != "TYPE", ]
da <- da[!is.na(da$NAME) & da$NAME != "TYPE", ]
da$X <- as.numeric(da$X)
da$Y <- as.numeric(da$Y)

# align nuclei with donor metadata
idx <- match(da$NAME, meta$NAME)
stopifnot(nrow(da) == 22048, !anyDuplicated(meta$NAME),
          !anyDuplicated(da$NAME), !anyNA(da$X), !anyNA(da$Y),
          all(da$NAME %in% barcodes), !anyNA(idx))

da <- cbind(da, meta[idx, setdiff(names(meta), names(da)), drop = FALSE])

# nuclei used for donor pseudobulk
selected <- with(da, Status %in% c("Ctrl", "PD") &
                   FACS_Classification == "Positive" &
                   species__ontology_label == "Homo sapiens" &
                   organ__ontology_label == "substantia nigra pars compacta")
donors <- unique(da[selected, c("donor_id", "Status")])
stopifnot(sum(selected) == 17944, nrow(donors) == 14,
          !anyNA(donors$donor_id), !anyDuplicated(donors$donor_id),
          sum(donors$Status == "Ctrl") == 8, sum(donors$Status == "PD") == 6)

saveRDS(da, file.path(prep_dir, "Kamath_DA_published_UMAP_with_metadata.rds"))
