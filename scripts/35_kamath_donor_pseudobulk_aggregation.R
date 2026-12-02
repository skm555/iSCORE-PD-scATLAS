# 35 | kamath raw count aggregation by donor

data_dir <- "data/Kamath/GSE178265"
prep_dir <- "results/S29/Kamath"
pseudobulk_dir <- file.path(prep_dir, "Kamath_pseudobulk")
dir.create(pseudobulk_dir, recursive = TRUE, showWarnings = FALSE)

matrix_file <- file.path(data_dir, "GSE178265_Homo_matrix.mtx.gz")
barcodes <- read.delim(file.path(data_dir, "GSE178265_Homo_bcd.tsv.gz"),
                       header = FALSE)[[1]]
features <- read.delim(file.path(data_dir, "GSE178265_Homo_features.tsv.gz"),
                       header = FALSE)

md <- readRDS(file.path(prep_dir, "Kamath_DA_published_UMAP_with_metadata.rds")) |>
  dplyr::filter(Status %in% c("Ctrl", "PD"),
                FACS_Classification == "Positive",
                species__ontology_label == "Homo sapiens",
                organ__ontology_label == "substantia nigra pars compacta")

matrix_col <- match(md$NAME, barcodes)
donor_levels <- sort(unique(as.character(md$donor_id)))
donor_idx <- match(md$donor_id, donor_levels)
if (anyNA(matrix_col) || anyNA(donor_idx)) stop("missing barcode or donor")

# align matrix dimensions with features and barcodes
con <- gzfile(matrix_file, "rt")
dims <- scan(con, nmax = 3, comment.char = "%", quiet = TRUE)
close(con)
stopifnot(all(dims[1:2] == c(nrow(features), length(barcodes))))

map_file <- file.path(pseudobulk_dir, "_selected_matrix_columns_to_donor.tsv")
triplet_file <- file.path(pseudobulk_dir, "_donor_triplets.tsv")
write.table(data.frame(matrix_col, donor_idx), map_file,
            sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

# stream counts by donor
status <- system2("bash", args = shQuote(c(
  "35_aggregate_kamath_counts.sh", path.expand(matrix_file),
  path.expand(map_file), path.expand(triplet_file))))
if (status != 0) stop("raw count aggregation failed")

trip <- read.table(triplet_file, col.names = c("gene_idx", "donor_idx", "count"))
pb_raw <- Matrix::sparseMatrix(i = trip$gene_idx, j = trip$donor_idx,
                              x = trip$count,
                              dims = c(nrow(features), length(donor_levels)))

# sum counts for duplicate gene symbols after donor aggregation
gene_symbol <- as.character(features[[2]])
valid <- !is.na(gene_symbol) & nzchar(trimws(gene_symbol))
pb <- rowsum(as.matrix(pb_raw[valid, , drop = FALSE]),
             group = gene_symbol[valid], reorder = FALSE)
pb <- Matrix::Matrix(pb, sparse = TRUE)
colnames(pb) <- donor_levels

# donor covariates
md$Donor_Age <- as.numeric(md$Donor_Age)
md$Donor_PMI <- as.numeric(md$Donor_PMI)
donor_covariates <- dplyr::distinct(md, donor_id, Status, sex, Donor_Age)
if (anyDuplicated(donor_covariates$donor_id)) stop("conflicting donor metadata")

donor_md <- md |>
  dplyr::group_by(donor_id) |>
  dplyr::summarise(
    Status = dplyr::first(Status), sex = dplyr::first(sex),
    Donor_Age = dplyr::first(Donor_Age), Donor_PMI = dplyr::first(Donor_PMI),
    n_cells = dplyr::n(), n_libraries = dplyr::n_distinct(libname),
    .groups = "drop") |>
  as.data.frame()
rownames(donor_md) <- donor_md$donor_id
donor_md <- donor_md[colnames(pb), ]

saveRDS(list(counts = pb, colData = donor_md),
        file.path(pseudobulk_dir, "Kamath_allDA_donor_pseudobulk.rds"))
write.csv(donor_md, file.path(pseudobulk_dir, "Kamath_allDA_donor_metadata.csv"),
          row.names = FALSE)
unlink(c(map_file, triplet_file))
