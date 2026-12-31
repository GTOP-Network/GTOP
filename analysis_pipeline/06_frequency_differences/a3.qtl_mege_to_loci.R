#!/usr/bin/env Rscript

# ==============================================================================
# fine-mapping QTL to independent loci
# ==============================================================================

#%% ------------------------ 0. prepare files (packages, input files, output files)
suppressPackageStartupMessages({
    library(data.table)
    library(tidyverse)
    library(ggrastr)
    library(igraph)
    data.table::setDTthreads(1L)
})

# ------------ input
IN_SUSIE_FILE <- "/path/to/output/data/fine_mapped_gtop_xqtl.txt"
IN_AF_FILE <- "/path/to/output/data/integrated_freq.txt"

PLINK_BIN <- "/path/to/plink2"
GTOP_BFILE <- "/path/to/xqtl_atlas/data/genotype/gtop/gtop_snv.maf05"
KGP_BFILE <- "/path/to/data/1000G/five_ancestry_groups/EAS/1000G.EAS.maf01"


theme_pub <- function(base_size = 12) {
    theme_classic(base_size = base_size) +
        theme(
            axis.text = element_text(color = "black", size = base_size),
            axis.title = element_text(color = "black", size = base_size),
            axis.line = element_line(
                colour = "black",
                linewidth = 0.5,
                lineend = "round"
            ),
            axis.ticks = element_line(color = "black", linewidth = 0.5),
            axis.ticks.length = unit(0.15, "cm"),
            plot.title = element_text(face = "bold", hjust = 0),
            plot.subtitle = element_text(hjust = 0),
            legend.text = element_text(color = "black", size = base_size)
        )
}


#%% ------------------------ 1. Load GTOP data (GTOP variant, allele frequency)
snv_freq_res <- fread(IN_AF_FILE)
raw_susie_res <- fread(IN_SUSIE_FILE)

# Limit each PLINK/R LD batch to a small number of genes.
GENE_BATCH_SIZE <- 50L
PLINK_THREADS <- 2L
KGP_IDS <- unique(fread(
    paste0(KGP_BFILE, ".bim"),
    header = FALSE,
    select = 2L,
    colClasses = "character"
)[[1L]])
GTOP_IDS <- unique(fread(
    paste0(GTOP_BFILE, ".bim"),
    header = FALSE,
    select = 2L,
    colClasses = "character"
)[[1L]])

ju_tu_filtering <- fread(
    "/path/to/output/xQTL_effect_filter_Nature_2st_Revision/Results_delta_summary/SNV.all_QTL.delta.txt.gz"
)
ju_tu_filtering1 <- ju_tu_filtering[abs(delta_mean_usage) >= 0.1]


lapply(c("snv_juqtl", "snv_tuqtl"), function(tmp_qtl_type) {
    PATH_COLLAPSE_RES <- sprintf(
        "/path/to/output/data/cs_combining/%s/ld_adjusted_loci_results.tsv",
        tmp_qtl_type
    )

    ## result
    susie_collapse <- fread(PATH_COLLAPSE_RES)

    susie_collapse <- susie_collapse |> separate_rows(indep_loci, sep = ";")
    susie_collapse$cs_id <- susie_collapse$indep_loci
    susie_collapse <- susie_collapse |> separate_rows(cs_id, sep = ",")
    setDT(susie_collapse)

    if (!grepl("eqtl", tmp_qtl_type)) {
        tmp_susie_res <- raw_susie_res[xqtl_type == tmp_qtl_type]
        tmp_susie_res <- merge(
            tmp_susie_res,
            ju_tu_filtering1[, .(tissue, phenotype_id)],
            by = c("tissue", "phenotype_id")
        )

        susie_res <- merge(
            tmp_susie_res,
            susie_collapse[, .(
                tissue,
                phenotype_id,
                xqtl_type,
                cs_id,
                indep_loci
            )],
            by = c("tissue", "phenotype_id", "xqtl_type", "cs_id"),
            all.x = TRUE
        )
    } else {
        susie_res <- merge(
            raw_susie_res[xqtl_type == tmp_qtl_type],
            susie_collapse[, .(
                tissue,
                phenotype_id,
                xqtl_type,
                cs_id,
                indep_loci
            )],
            by = c("tissue", "phenotype_id", "xqtl_type", "cs_id"),
            all.x = TRUE
        )
    }

    susie_res$indep_loci[is.na(susie_res$indep_loci)] <- susie_res$cs_id[is.na(
        susie_res$indep_loci
    )]

    ## gene count
    susie_res[, gene_n := uniqueN(tissue), by = .(ensg, xqtl_type)]
    susie_res$indep_loci <- paste0(susie_res$tissue, "_", susie_res$indep_loci)

    used_df1 <- susie_res[gene_n == 1]
    used_df1 <- used_df1[, .(
        xqtl_type,
        tissue,
        phenotype_id,
        variant_id,
        indep_loci,
        pip,
        ensg,
        symbol
    )]

    ## All variants in each pre-collapsed credible set
    gene_multi_cs <- susie_res[
        gene_n > 1L,
        .(cs_vars = list(sort(unique(variant_id)))),
        by = .(ensg, symbol, xqtl_type, indep_loci)
    ]

    run_ld <- function(bfile, snp_file, out_pref) {
        ld_file <- paste0(out_pref, ".vcor")

        cmd <- paste(
            PLINK_BIN,
            "--bfile",
            bfile,
            "--extract",
            snp_file,
            "--r2-unphased",
            "--ld-window 999999",
            "--ld-window-kb 1000",
            "--ld-window-r2 0",
            "--out",
            out_pref,
            "--threads",
            PLINK_THREADS,
            "--silent"
        )

        unlink(ld_file)
        status <- system(
            cmd,
            ignore.stdout = TRUE,
            ignore.stderr = TRUE
        )

        if (status != 0L || !file.exists(ld_file)) {
            stop(sprintf(
                "PLINK failed (status %s): inspect %s.log",
                status,
                out_pref
            ))
        }

        fread(ld_file)[,
            .(
                SNP_A = ID_A,
                SNP_B = ID_B,
                R2 = UNPHASED_R2
            )
        ]
    }

    run_1KGP_GTOP <- function(tmp_snps) {
        ld_tmp_dir <- sprintf(
            "/path/to/output/data/cs_combining/%s/ld_tmp",
            tmp_qtl_type
        )

        dir.create(ld_tmp_dir, recursive = TRUE, showWarnings = FALSE)

        tag <- sprintf(
            "%s_%d",
            sprintf("batch_%05d", batch_id),
            length(tmp_snps)
        )
        snp_file <- file.path(
            ld_tmp_dir,
            paste0(tag, ".snplist")
        )

        kgp_pref <- file.path(ld_tmp_dir, paste0(tag, "_1KGP_EAS"))
        empty_ld <- function() {
            data.table(SNP_A = character(), SNP_B = character(), R2 = numeric())
        }
        panel_ld <- function(bfile, ids, pref) {
            v <- intersect(tmp_snps, ids)
            if (length(v) < 2L) {
                return(empty_ld())
            }
            writeLines(v, snp_file)
            ans <- run_ld(bfile, snp_file, pref)
            unlink(paste0(pref, ".vcor"))
            ans
        }

        kgp_ld <- panel_ld(KGP_BFILE, KGP_IDS, kgp_pref)

        kgp_ld[,
            ld_source := "1KGP-EAS"
        ]

        ## 2. GTOP
        gtop_pref <- file.path(
            ld_tmp_dir,
            paste0(tag, "_GTOP")
        )

        gtop_ld <- panel_ld(GTOP_BFILE, GTOP_IDS, gtop_pref)

        gtop_ld[,
            ld_source := "GTOP"
        ]

        kgp_ld <- kgp_ld[!is.na(R2)]
        gtop_ld <- gtop_ld[!is.na(R2)]

        ## 3. Define orientation-independent pair rs1-rs2 == rs2-rs1
        if (nrow(kgp_ld)) {
            kgp_ld[,
                pair_id := paste(
                    pmin(SNP_A, SNP_B),
                    pmax(SNP_A, SNP_B),
                    sep = "||"
                )
            ]
        }

        if (nrow(gtop_ld)) {
            gtop_ld[,
                pair_id := paste(
                    pmin(SNP_A, SNP_B),
                    pmax(SNP_A, SNP_B),
                    sep = "||"
                )
            ]
        }

        ## 4. Remove GTOP pairs already available  in 1KGP-EAS
        if (nrow(kgp_ld) && nrow(gtop_ld)) {
            gtop_ld <- gtop_ld[
                !pair_id %chin% kgp_ld$pair_id
            ]
        }

        ## 5. Merge
        res <- rbindlist(
            list(
                kgp_ld,
                gtop_ld
            ),
            use.names = TRUE,
            fill = TRUE
        )

        if ("pair_id" %in% names(res)) {
            res[, pair_id := NULL]
        }

        message(
            sprintf(
                "1KGP=%d pairs; GTOP supplement=%d pairs; total=%d",
                nrow(kgp_ld),
                nrow(gtop_ld),
                nrow(res)
            )
        )
        return(res)
    }

    R2_THRESH <- 0.01

    # All CSs for a gene remain in the same batch.
    gene_groups <- gene_multi_cs[,
        .(rows = list(.I)),
        by = .(ensg, symbol, xqtl_type)
    ]

    count_loci <- function(cs_dt, batch_ld) {
        cs_names <- cs_dt$indep_loci
        n_cs <- length(cs_names)
        if (n_cs == 1L) {
            return(cs_names[1L])
        }
        all_vars <- unique(unlist(cs_dt$cs_vars, use.names = FALSE))

        # Match integer variant indices within this gene.
        ia <- match(batch_ld$SNP_A, all_vars, nomatch = 0L)
        ib <- match(batch_ld$SNP_B, all_vars, nomatch = 0L)
        keep <- ia > 0L & ib > 0L
        ia <- ia[keep]
        ib <- ib[keep]

        cs_idx <- lapply(cs_dt$cs_vars, match, table = all_vars)
        adj <- matrix(0L, n_cs, n_cs)
        for (i in seq_len(n_cs - 1L)) {
            v <- cs_idx[[i]]
            linked <- unique(c(v, ib[ia %in% v], ia[ib %in% v]))
            for (j in seq.int(i + 1L, n_cs)) {
                if (any(cs_idx[[j]] %in% linked)) {
                    adj[i, j] <- adj[j, i] <- 1L
                }
            }
        }
        comp <- igraph::components(
            igraph::graph_from_adjacency_matrix(
                adj,
                mode = "undirected",
                diag = FALSE
            )
        )
        out_cs <- vapply(
            seq_len(comp$no),
            function(i) {
                paste(sort(cs_names[comp$membership == i]), collapse = "|")
            },
            character(1)
        )
        paste(out_cs, collapse = ";")
    }

    # Avoid nested data.table grouped queries against a huge global LD table.
    n_groups <- nrow(gene_groups)
    results <- vector("list", n_groups)
    if (n_groups > 0L) {
        starts <- seq.int(1L, n_groups, by = GENE_BATCH_SIZE)
        for (batch_id in seq_along(starts)) {
            batch_groups <- seq.int(
                starts[batch_id],
                min(starts[batch_id] + GENE_BATCH_SIZE - 1L, n_groups)
            )
            batch_rows <- unlist(
                gene_groups$rows[batch_groups],
                use.names = FALSE
            )
            batch_vars <- unique(unlist(
                gene_multi_cs$cs_vars[batch_rows],
                use.names = FALSE
            ))
            message(sprintf(
                "[%s] Batch %d/%d | %d genes | %d variants",
                tmp_qtl_type,
                batch_id,
                length(starts),
                length(batch_groups),
                length(batch_vars)
            ))

            batch_ld <- run_1KGP_GTOP(batch_vars)
            batch_ld <- batch_ld[!is.na(R2) & R2 > R2_THRESH, .(SNP_A, SNP_B)]
            for (k in batch_groups) {
                cs_dt <- gene_multi_cs[gene_groups$rows[[k]]]
                message(sprintf(
                    " %d/%d | %s | %d CS | %d variants",
                    k,
                    n_groups,
                    cs_dt$symbol[1L],
                    nrow(cs_dt),
                    length(unique(unlist(cs_dt$cs_vars)))
                ))
                loci <- count_loci(cs_dt, batch_ld)
                results[[k]] <- data.table(
                    ensg = cs_dt$ensg[1L],
                    symbol = cs_dt$symbol[1L],
                    xqtl_type = cs_dt$xqtl_type[1L],
                    tissue_indep_loci = loci,
                    n_after = length(strsplit(loci, ";", fixed = TRUE)[[1L]])
                )
                message(sprintf(
                    "    => %d independent locus/loci",
                    results[[k]]$n_after
                ))
            }
            rm(batch_ld, batch_vars, batch_rows, cs_dt)
            gc(verbose = FALSE)
        }
    }
    ld_multi <- if (n_groups > 0L) {
        rbindlist(results)
    } else {
        gene_groups[
            0L,
            .(
                ensg,
                symbol,
                xqtl_type,
                tissue_indep_loci = character(),
                n_after = integer()
            )
        ]
    }
    rm(results, gene_groups)

    res_multi <- ld_multi |> separate_rows(tissue_indep_loci, sep = ";")
    res_multi$loci_id <- res_multi$tissue_indep_loci
    res_multi <- res_multi |> separate_rows(tissue_indep_loci, sep = "\\|")
    setDT(res_multi)

    used_df3 <- merge(
        susie_res,
        res_multi[, .(
            ensg,
            symbol,
            xqtl_type,
            indep_loci = tissue_indep_loci,
            n_after,
            loci_id
        )],
        by = c(
            "symbol",
            "ensg",
            "xqtl_type",
            "indep_loci"
        )
    )
    used_df3 <- used_df3[, .(
        xqtl_type,
        tissue,
        phenotype_id,
        variant_id,
        indep_loci = loci_id,
        pip,
        ensg,
        symbol
    )]

    used_df <- rbind(used_df1, used_df3)

    fwrite(
        used_df,
        sprintf(
            "/path/to/output/data/cs_combining/%s/collapsed_cs_results.txt",
            tmp_qtl_type
        ),
        sep = "\t"
    )
})


lapply(c("snv_eqtl", "snv_juqtl", "snv_tuqtl"), function(tmp_qtl_type) {
    used_df <- fread(sprintf(
        "/path/to/output/data/cs_combining/%s/collapsed_cs_results.txt",
        tmp_qtl_type
    ))

    ## freq
    fm_freq_res <- merge(
        used_df,
        snv_freq_res[, .(
            variant_id = chr_pos_ref_alt,
            type_afr,
            type_eur,
            type_sas,
            type_amr,
            type_neas
        )],
        by = "variant_id"
    )

    fm_freq_res <- fm_freq_res |>
        group_by(ensg, indep_loci) |>
        mutate(sum_pip = sum(pip))

    setDT(fm_freq_res)

    onehot_reshape <- function(idata, indep_name, icol_name) {
        #
        col_indep <- enquo(indep_name)
        col_sym <- enquo(icol_name)
        col_name_str <- rlang::as_name(col_sym)
        new_col_name <- paste0("new_", col_name_str)
        # 1. one-hot
        onehot_data <- idata %>%
            dplyr::select(!!col_sym) %>%
            model.matrix(~ . - 1, data = .)

        oh_cols <- colnames(onehot_data)
        if (length(oh_cols) == 0) {
            stop("No one-hot encoded columns generated.")
        }

        # 2. weight
        pip_weights <- idata$pip
        onehot_weighted <- sweep(onehot_data, 1, pip_weights, `*`)

        # 3. merge meta data
        combined <- idata %>%
            dplyr::select(!!col_indep, !!col_sym) %>%
            as.data.frame() %>%
            cbind(onehot_weighted)

        # 4. indep_loci
        result <- combined %>%
            dplyr::group_by(.data[[col_indep]]) %>%
            dplyr::summarise(
                across(all_of(oh_cols), sum, .names = "{.col}")
            )

        # 5. max weighted value
        value_matrix <- as.matrix(result[oh_cols])
        if (!any(grepl("U$", colnames(value_matrix)))) {
            f_af_type <- apply(value_matrix, 1, function(x) {
                if (x[2] / sum(x[1:2]) > 0.9) {
                    return("R")
                } else {
                    return("C")
                }
            })
        } else {
            f_af_type <- apply(value_matrix, 1, function(x) {
                if (sum(x[2:3]) / sum(x) > 0.9) {
                    if (x[3] / sum(x[2:3]) > 0.9) {
                        return("U")
                    } else {
                        return("R")
                    }
                } else {
                    return("C")
                }
            })
        }

        table(f_af_type)
        setDT(result)
        result[[new_col_name]] <- f_af_type

        return(result)
    }

    fm_freq_res$gene_locus <- paste0(
        fm_freq_res$ensg,
        ";",
        fm_freq_res$indep_loci
    )

    fm_type1 <- onehot_reshape(
        idata = fm_freq_res,
        indep_name = "gene_locus",
        icol_name = "type_afr"
    )
    fm_type2 <- onehot_reshape(
        idata = fm_freq_res,
        indep_name = "gene_locus",
        icol_name = "type_eur"
    )
    fm_type3 <- onehot_reshape(
        idata = fm_freq_res,
        indep_name = "gene_locus",
        icol_name = "type_sas"
    )
    fm_type4 <- onehot_reshape(
        idata = fm_freq_res,
        indep_name = "gene_locus",
        icol_name = "type_amr"
    )
    fm_type5 <- onehot_reshape(
        idata = fm_freq_res,
        indep_name = "gene_locus",
        icol_name = "type_neas"
    )

    fm_type <- cbind(
        fm_type1[, .SD, .SDcols = c(1, ncol(fm_type1))],
        fm_type2[, .SD, .SDcols = ncol(fm_type2)],
        fm_type3[, .SD, .SDcols = ncol(fm_type3)],
        fm_type4[, .SD, .SDcols = ncol(fm_type4)],
        fm_type5[, .SD, .SDcols = ncol(fm_type5)]
    )
    dir.create("/path/to/output/data/fm_freq")
    fwrite(
        fm_type,
        sprintf("/path/to/output/data/fm_freq/%s_res.txt", tmp_qtl_type),
        sep = "\t"
    )

    fm_type_df <- unique(fm_type[,
        .(
            gene_locus,
            afr = new_type_afr,
            eur = new_type_eur,
            sas = new_type_sas,
            amr = new_type_amr,
            neas = new_type_neas
        )
    ])

    fm_type_df[,
        (2:6) := lapply(.SD, function(x) {
            ifelse(
                x == "U",
                0,
                ifelse(x == "R", 0.01, ifelse(x == "C", 0.1, x))
            )
        }),
        .SDcols = 2:6
    ]

    table(rowSums(fm_type_df[, 2:6] < 0.1) > 0)
    table(rowSums(fm_type_df[, 2:5] < 0.1) > 0)

    fm_rare_type_df <- fm_type_df[rowSums(fm_type_df[, 2:5] < 0.1) > 0, ]

    fwrite(
        fm_rare_type_df,
        file = sprintf(
            "/path/to/output/data/fm_freq/%s_fm_rare.txt",
            tmp_qtl_type
        ),
        sep = "\t"
    )
})
