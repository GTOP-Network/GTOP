#!/usr/bin/env Rscript

# ==============================================================================
# Fine-mapping summary (Xudong Zou, GTOP xQTL fine-mapping)
# ==============================================================================

#%% ------------------------ prepare files (packages, input files, output files)
suppressPackageStartupMessages({
    library(data.table)
    library(tidyverse)
    library(ggrastr)
    library(pbmcapply)
    library(igraph)
})
data.table::setDTthreads(1L)

# ------------ input
IN_EQTL_FILE <- "/path/to/input/SuSiE_finemapping_summary/GTOP_finemapping.eQTL.snv_all_tissues.txt"
IN_JUQTL_FILE <- "/path/to/input/SuSiE_finemapping_summary/GTOP_finemapping.ju_sQTL.snv_all_tissues.txt"
IN_TUQTL_FILE <- "/path/to/input/SuSiE_finemapping_summary/GTOP_finemapping.tu_sQTL.snv_all_tissues.txt"

PLINK_BIN <- "/path/to/plink2"
GTOP_BFILE <- "/path/to/data/genotype/gtop/gtop_snv.maf05"
KGP_BFILE <- "/path/to/data/1000G/five_ancestry_groups/EAS/1000G.EAS.maf01"
R2_THRESH <- 0.01
LD_BATCH_MAX_GROUPS <- 25L
LD_BATCH_MAX_VARIANTS <- 600L
LD_WINDOW_KB <- 99999L
PLINK_THREADS <- 1L
PLINK_MEMORY_MB <- 1024L

# ------------ output
OUT_FM_FILE <- "/path/to/output/data/fine_mapped_gtop_xqtl.txt"

# ------------ function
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


#%% ------------------------ Load fine-mapping data (Add gene name, symbol)
local({
    eqtl_susie <- fread(IN_EQTL_FILE)[, .(
        xqtl_type = "snv_eqtl",
        tissue = Tissue,
        phenotype_id = locus_id,
        cs_id = cs,
        cs_size,
        variant_id,
        pip
    )]
    length(unique(paste0(
        eqtl_susie$tissue,
        "_",
        eqtl_susie$phenotype_id,
        "_",
        eqtl_susie$cs_id
    )))

    juqtl_susie <- fread(IN_JUQTL_FILE)[, .(
        xqtl_type = "snv_juqtl",
        tissue = Tissue,
        phenotype_id = locus_id,
        cs_id = cs,
        cs_size,
        variant_id,
        pip
    )]

    juqtl_susie$ensg <- gsub(".+:", "", juqtl_susie$phenotype_id)
    length(unique(paste0(
        juqtl_susie$tissue,
        "_",
        juqtl_susie$ensg,
        "_",
        juqtl_susie$cs_id
    )))

    tuqtl_susie <- fread(IN_TUQTL_FILE)[, .(
        xqtl_type = "snv_tuqtl",
        tissue = Tissue,
        phenotype_id = locus_id,
        cs_id = cs,
        cs_size,
        variant_id,
        pip
    )]

    tuqtl_susie$ensg <- gsub(".+_", "", tuqtl_susie$phenotype_id)
    length(unique(paste0(
        tuqtl_susie$tissue,
        "_",
        tuqtl_susie$phenotype_id,
        "_",
        tuqtl_susie$cs_id
    )))

    length(unique(c(
        paste0(
            juqtl_susie$tissue,
            "_",
            juqtl_susie$ensg,
            "_",
            juqtl_susie$cs_id
        ),
        paste0(
            tuqtl_susie$tissue,
            "_",
            tuqtl_susie$phenotype_id,
            "_",
            tuqtl_susie$cs_id
        )
    )))

    eqtl_lead_qtl <- fread(
        "/path/to/xqtl_atlas/gtop/snv_eqtl/07_summary/lead_qtl.txt.gz"
    )
    juqtl_lead_qtl <- fread(
        "/path/to/xqtl_atlas/gtop/snv_juqtl/07_summary/lead_qtl.txt.gz"
    )
    tuqtl_lead_qtl <- fread(
        "/path/to/xqtl_atlas/gtop/snv_tuqtl/07_summary/lead_qtl.txt.gz"
    )

    eqtl_susie <- merge(
        eqtl_susie,
        eqtl_lead_qtl[, .(
            tissue,
            phenotype_id,
            ensg = if ("ensg" %in% names(eqtl_lead_qtl)) ensg else phenotype_id,
            stable_ensg,
            symbol
        )],
        by = c("tissue", "phenotype_id")
    )

    juqtl_susie <- merge(
        juqtl_susie,
        juqtl_lead_qtl[, .(tissue, phenotype_id, ensg, stable_ensg, symbol)],
        by = c("tissue", "phenotype_id", "ensg")
    )

    tuqtl_susie <- merge(
        tuqtl_susie,
        tuqtl_lead_qtl[, .(tissue, phenotype_id, ensg, stable_ensg, symbol)],
        by = c("tissue", "phenotype_id", "ensg")
    )

    susie_res <- rbind(eqtl_susie, juqtl_susie, tuqtl_susie)
    print(table(susie_res$xqtl_type))

    cat(sprintf(
        "Unique genes — eQTL: %d | other xQTL: %d\n",
        uniqueN(susie_res$ensg[susie_res$xqtl_type == "snv_eqtl"]),
        uniqueN(susie_res$ensg[susie_res$xqtl_type != "snv_eqtl"])
    ))

    colnames(susie_res)[colnames(susie_res) == "variant_id"] <- "rsid"

    CHRPOS_RSID <- fread(
        "/path/to/xqtl_atlas/data/genotype/gtop/gtop_chrpos_rsid.txt",
        col.names = c("variant_id", "rsid")
    )

    susie_res <- merge(
        susie_res,
        CHRPOS_RSID[, .(variant_id, rsid)],
        by = "rsid",
        all.x = TRUE
    )

    dir.create(
        dirname(OUT_FM_FILE),
        recursive = TRUE,
        showWarnings = FALSE
    )

    fwrite(susie_res, OUT_FM_FILE, sep = "\t")
})
invisible(gc())


#%% ------------------------ CS distribution and inter/intra-CS LD analysis
raw_susie_res <- fread(OUT_FM_FILE)

read_panel_ids <- function(bfile) {
    fread(
        paste0(bfile, ".bim"),
        header = FALSE,
        select = 2L,
        colClasses = "character"
    )[[1L]]
}

kgp_ids <- read_panel_ids(KGP_BFILE)
gtop_ids <- read_panel_ids(GTOP_BFILE)

ld_input_paths <- c(
    PLINK_BIN,
    paste0(KGP_BFILE, c(".bed", ".bim", ".fam")),
    paste0(GTOP_BFILE, c(".bed", ".bim", ".fam"))
)
ld_input_info <- file.info(ld_input_paths)[, c("size", "mtime")]

ld_checkpoint_dir <- function(ld_tmp_dir, multi_cs) {
    signature_file <- tempfile(tmpdir = ld_tmp_dir)
    on.exit(unlink(signature_file))
    saveRDS(
        list(
            version = 1L,
            threshold = R2_THRESH,
            window_kb = LD_WINDOW_KB,
            batch_max_groups = LD_BATCH_MAX_GROUPS,
            batch_max_variants = LD_BATCH_MAX_VARIANTS,
            inputs = ld_input_info,
            cs = as.list(multi_cs)
        ),
        signature_file,
        compress = FALSE
    )
    file.path(
        ld_tmp_dir,
        paste0("checkpoints_", unname(tools::md5sum(signature_file)))
    )
}

save_ld_checkpoint <- function(batch_result, checkpoint) {
    pending <- tempfile("pending_", tmpdir = dirname(checkpoint))
    on.exit(unlink(pending))
    saveRDS(batch_result, pending)
    if (!file.rename(pending, checkpoint)) {
        stop(sprintf("Could not save LD checkpoint: %s", checkpoint))
    }
}

make_ld_batches <- function(group_sizes) {
    batch <- integer(length(group_sizes))
    batch_id <- 1L
    n_groups <- 0L
    n_variants <- 0L
    for (i in seq_along(group_sizes)) {
        if (
            n_groups > 0L &&
                (n_groups >= LD_BATCH_MAX_GROUPS ||
                    n_variants + group_sizes[i] > LD_BATCH_MAX_VARIANTS)
        ) {
            batch_id <- batch_id + 1L
            n_groups <- 0L
            n_variants <- 0L
        }
        batch[i] <- batch_id
        n_groups <- n_groups + 1L
        n_variants <- n_variants + group_sizes[i]
    }
    split(seq_along(group_sizes), batch)
}

lapply(c("snv_eqtl", "snv_juqtl", "snv_tuqtl"), function(tmp_qtl_type) {
    ld_tmp_dir <- sprintf("output/data/cs_combining/%s/ld_tmp", tmp_qtl_type)
    dir.create(ld_tmp_dir, recursive = TRUE, showWarnings = FALSE)

    out_figure_dir <- sprintf(
        "output/figures/cs_combining/%s/",
        tmp_qtl_type
    )
    dir.create(out_figure_dir, recursive = TRUE, showWarnings = FALSE)

    ## Load dat
    qtl_susie_res <- raw_susie_res[xqtl_type == tmp_qtl_type]

    ## Select the highest- and lowest-PIP variants for the LD distribution plot.
    qtl_susie_res[,
        cs_n := uniqueN(cs_id),
        by = .(tissue, phenotype_id, ensg, xqtl_type)
    ]

    multi_leads <- qtl_susie_res[
        cs_n > 1L,
        {
            i <- which.max(pip)
            j <- which.min(pip)
            .(
                lead_var = variant_id[i],
                lead_pip = pip[i],
                min_var = variant_id[j],
                min_pip = pip[j]
            )
        },
        by = .(tissue, phenotype_id, ensg, xqtl_type, cs_id)
    ]
    cat(sprintf("Rows in multi-CS variant set: %d\n", nrow(multi_leads)))

    run_ld <- function(
        bfile,
        panel_ids,
        variants,
        snp_file,
        out_pref,
        keep_vcor
    ) {
        panel_vars <- intersect(variants, panel_ids)
        if (length(panel_vars) < 2L) {
            return(data.table(
                SNP_A = character(),
                SNP_B = character(),
                R2 = numeric()
            ))
        }

        ld_file <- paste0(out_pref, ".vcor")
        unlink(ld_file)
        writeLines(panel_vars, snp_file)

        stderr_file <- paste0(out_pref, ".stderr")
        status <- system2(
            PLINK_BIN,
            args = c(
                "--bfile",
                shQuote(bfile),
                "--extract",
                shQuote(snp_file),
                "--r2-unphased",
                "--ld-window",
                "999999",
                "--ld-window-kb",
                as.character(LD_WINDOW_KB),
                "--ld-window-r2",
                "0",
                "--threads",
                as.character(PLINK_THREADS),
                "--memory",
                as.character(PLINK_MEMORY_MB),
                "--out",
                shQuote(out_pref),
                "--silent"
            ),
            stdout = FALSE,
            stderr = stderr_file
        )

        if (status != 0L || !file.exists(ld_file)) {
            stop(sprintf(
                "PLINK failed (status %s): inspect %s.log and %s",
                status,
                out_pref,
                stderr_file
            ))
        }
        if (!keep_vcor) {
            on.exit(unlink(ld_file), add = TRUE)
        }

        fread(
            ld_file,
            select = c("ID_A", "ID_B", "UNPHASED_R2"),
            colClasses = list(character = c("ID_A", "ID_B"))
        )[,
            .(
                SNP_A = ID_A,
                SNP_B = ID_B,
                R2 = UNPHASED_R2
            )
        ]
    }

    ## GTOP fills pairs without a usable 1KGP-EAS LD value.
    run_reference_ld <- function(variants, out_pref, for_merging = FALSE) {
        kgp_ld <- run_ld(
            KGP_BFILE,
            kgp_ids,
            variants,
            paste0(out_pref, "_1KGP_EAS.snplist"),
            paste0(out_pref, "_1KGP_EAS"),
            keep_vcor = !for_merging
        )[!is.na(R2)]
        gtop_ld <- run_ld(
            GTOP_BFILE,
            gtop_ids,
            variants,
            paste0(out_pref, "_GTOP.snplist"),
            paste0(out_pref, "_GTOP"),
            keep_vcor = !for_merging
        )[!is.na(R2)]
        if (for_merging) {
            gtop_ld <- gtop_ld[R2 > R2_THRESH]
        }

        kgp_ld[, `:=`(
            ld_source = "1KGP-EAS",
            var1 = pmin(SNP_A, SNP_B),
            var2 = pmax(SNP_A, SNP_B)
        )]
        gtop_ld[, `:=`(
            ld_source = "GTOP",
            var1 = pmin(SNP_A, SNP_B),
            var2 = pmax(SNP_A, SNP_B)
        )]
        gtop_ld <- gtop_ld[!kgp_ld, on = .(var1, var2)]
        # Apply the threshold to 1KGP after it has excluded GTOP duplicates.
        if (for_merging) {
            return(rbindlist(list(
                kgp_ld[R2 > R2_THRESH, .(SNP_A, SNP_B)],
                gtop_ld[, .(SNP_A, SNP_B)]
            )))
        }
        rbindlist(list(kgp_ld, gtop_ld))
    }

    ##. Classify SNP pairs as intra- or inter-CS
    susie_cs_ld <- rbindlist(lapply(
        unique(multi_leads$tissue),
        function(tmp_tissue) {
            multi_cs_tissue <- multi_leads[
                tissue == tmp_tissue
            ]

            ## SNP -> phenotype / CS membership
            cs_membership <- unique(rbind(
                multi_cs_tissue[, .(
                    phenotype_id,
                    cs_id,
                    variant_id = lead_var
                )],
                multi_cs_tissue[, .(
                    phenotype_id,
                    cs_id,
                    variant_id = min_var
                )]
            ))

            tissue_vars <- unique(na.omit(cs_membership$variant_id))
            tag <- sprintf(
                "%s_%d",
                gsub("[^A-Za-z0-9._-]", "_", tmp_tissue),
                length(tissue_vars)
            )
            ld_pairs <- run_reference_ld(
                tissue_vars,
                file.path(ld_tmp_dir, tag)
            )
            ld_pairs <- unique(
                ld_pairs,
                by = c("var1", "var2")
            )

            ##---------------------------------------
            ## Construct SNP pairs within phenotype
            ##---------------------------------------
            pair_info <- merge(
                cs_membership[,
                    .(
                        phenotype_id,
                        cs1 = cs_id,
                        SNP_A = variant_id
                    )
                ],
                cs_membership[,
                    .(
                        phenotype_id,
                        cs2 = cs_id,
                        SNP_B = variant_id
                    )
                ],
                by = "phenotype_id",
                allow.cartesian = TRUE
            )

            ## remove self-pairs
            pair_info <- pair_info[
                SNP_A != SNP_B
            ]

            ## orientation-independent key
            pair_info[, `:=`(
                var1 = pmin(SNP_A, SNP_B),
                var2 = pmax(SNP_A, SNP_B),
                cs_min = pmin(cs1, cs2),
                cs_max = pmax(cs1, cs2)
            )]

            ## remove duplicates
            pair_info <- unique(
                pair_info,
                by = c(
                    "phenotype_id",
                    "cs_min",
                    "cs_max",
                    "var1",
                    "var2"
                )
            )

            ##---------------------------------------
            ## Add LD
            ##---------------------------------------
            tissue_res <- merge(
                pair_info,
                ld_pairs[,
                    .(
                        var1,
                        var2,
                        R2,
                        ld_source
                    )
                ],
                by = c("var1", "var2")
            )

            ##---------------------------------------
            ## Classify
            ##---------------------------------------
            tissue_res[,
                pair_type := fifelse(
                    cs_min == cs_max,
                    "Intra-credible set",
                    "Inter-credible set"
                )
            ]

            tissue_res[,
                tissue := tmp_tissue
            ]

            tissue_res
        }
    ))

    if (nrow(susie_cs_ld)) {
        ## Plot: intra- vs. inter-CS LD
        ggplot(susie_cs_ld, aes(x = pair_type, y = R2)) +
            rasterise(geom_boxplot(outlier.size = 1), dpi = 600) +
            labs(x = "", y = "Unphased r2") +
            theme_pub()

        ggsave(
            paste0(out_figure_dir, "ld_r2_among_cs.pdf"),
            width = 3,
            height = 4
        )

        susie_cs_ld |>
            group_by(pair_type) |>
            summarise(mean_r2 = mean(R2), .groups = "drop")
    }

    ## 3. Merge CSs using every variant in each set.
    multi_cs <- qtl_susie_res[
        cs_n > 1L,
        .(
            cs_vars = list(unique(variant_id[
                !is.na(variant_id) & nzchar(variant_id)
            ]))
        ),
        by = .(tissue, phenotype_id, ensg, xqtl_type, cs_id)
    ]

    rm(qtl_susie_res, susie_cs_ld, multi_leads)
    invisible(gc())

    cs_adjacency <- function(
        cs_dt,
        batch_ld,
        adj = matrix(0L, nrow(cs_dt), nrow(cs_dt))
    ) {
        all_vars <- unique(unlist(cs_dt$cs_vars, use.names = FALSE))
        ia <- match(batch_ld$SNP_A, all_vars, nomatch = 0L)
        ib <- match(batch_ld$SNP_B, all_vars, nomatch = 0L)
        keep <- ia > 0L & ib > 0L
        ia <- ia[keep]
        ib <- ib[keep]
        cs_indices <- lapply(cs_dt$cs_vars, match, table = all_vars)

        n_cs <- nrow(cs_dt)
        for (i in seq_len(n_cs - 1L)) {
            variants <- cs_indices[[i]]
            # Including the set's own variants also links sets that overlap.
            linked <- unique(c(
                variants,
                ib[ia %in% variants],
                ia[ib %in% variants]
            ))
            for (j in seq.int(i + 1L, n_cs)) {
                if (any(cs_indices[[j]] %in% linked)) {
                    adj[i, j] <- adj[j, i] <- 1L
                }
            }
        }
        adj
    }

    count_loci <- function(cs_dt, adj) {
        graph <- graph_from_adjacency_matrix(
            adj,
            mode = "undirected",
            diag = FALSE
        )
        comp <- components(graph)
        loci <- vapply(
            seq_len(comp$no),
            function(i) {
                paste(cs_dt$cs_id[comp$membership == i], collapse = ",")
            },
            character(1)
        )
        list(
            n_before = nrow(cs_dt),
            indep_loci = paste(loci, collapse = ";"),
            n_after = comp$no
        )
    }

    # Visit each pair of blocks in an oversized group, including each block itself.
    large_group_adjacency <- function(cs_dt, variants, work_dir) {
        block_size <- LD_BATCH_MAX_VARIANTS %/% 2L
        blocks <- split(variants, (seq_along(variants) - 1L) %/% block_size)
        adj <- matrix(0L, nrow(cs_dt), nrow(cs_dt))
        for (i in seq_along(blocks)) {
            for (j in seq.int(i, length(blocks))) {
                tile_vars <- union(blocks[[i]], blocks[[j]])
                tile_ld <- run_reference_ld(
                    tile_vars,
                    file.path(work_dir, sprintf("blocks_%03d_%03d", i, j)),
                    for_merging = TRUE
                )
                adj <- cs_adjacency(cs_dt, tile_ld, adj)
                rm(tile_ld)
                invisible(gc())
            }
        }
        adj
    }

    group_rows <- multi_cs[,
        .(
            rows = list(.I),
            n_variants = length(unique(unlist(cs_vars, use.names = FALSE)))
        ),
        by = .(tissue, phenotype_id, ensg, xqtl_type)
    ]
    results <- group_rows[
        0L,
        .(
            tissue,
            phenotype_id,
            ensg,
            xqtl_type,
            n_before = integer(),
            indep_loci = character(),
            n_after = integer()
        )
    ]
    if (nrow(group_rows)) {
        checkpoint_dir <- ld_checkpoint_dir(ld_tmp_dir, multi_cs)
        dir.create(checkpoint_dir, showWarnings = FALSE)
        batches <- make_ld_batches(group_rows$n_variants)
        batch_results <- vector("list", length(batches))
        resumed <- 0L

        for (batch_id in seq_along(batches)) {
            batch_groups <- batches[[batch_id]]
            checkpoint <- file.path(
                checkpoint_dir,
                sprintf("batch_%05d.rds", batch_id)
            )
            if (file.exists(checkpoint)) {
                cached <- tryCatch(readRDS(checkpoint), error = function(e) {
                    NULL
                })
                if (
                    is.data.table(cached) &&
                        nrow(cached) == length(batch_groups)
                ) {
                    batch_results[[batch_id]] <- cached
                    resumed <- resumed + 1L
                    next
                }
                warning(sprintf(
                    "Recomputing unreadable checkpoint: %s",
                    checkpoint
                ))
            }

            batch_cs <- multi_cs[unlist(
                group_rows$rows[batch_groups],
                use.names = FALSE
            )]
            batch_vars <- unique(unlist(batch_cs$cs_vars, use.names = FALSE))
            work_dir <- tempfile(
                sprintf("batch_%05d_", batch_id),
                tmpdir = checkpoint_dir
            )
            dir.create(work_dir)
            message(sprintf(
                "[%s] LD batch %d/%d: %d groups, %d variants | PLINK logs: %s",
                tmp_qtl_type,
                batch_id,
                length(batches),
                length(batch_groups),
                length(batch_vars),
                work_dir
            ))
            if (length(batch_vars) > LD_BATCH_MAX_VARIANTS) {
                adj <- large_group_adjacency(batch_cs, batch_vars, work_dir)
                batch_result <- batch_cs[,
                    count_loci(.SD, adj),
                    by = .(tissue, phenotype_id, ensg, xqtl_type),
                    .SDcols = "cs_id"
                ]
            } else {
                batch_ld <- run_reference_ld(
                    batch_vars,
                    file.path(work_dir, "ld"),
                    for_merging = TRUE
                )
                batch_result <- batch_cs[,
                    count_loci(.SD, cs_adjacency(.SD, batch_ld)),
                    by = .(tissue, phenotype_id, ensg, xqtl_type),
                    .SDcols = c("cs_id", "cs_vars")
                ]
                rm(batch_ld)
            }

            save_ld_checkpoint(batch_result, checkpoint)
            batch_results[[batch_id]] <- batch_result
            unlink(work_dir, recursive = TRUE)
            rm(batch_cs, batch_vars, batch_result)
            invisible(gc())
        }

        message(sprintf(
            "[%s] Reused %d completed LD batches",
            tmp_qtl_type,
            resumed
        ))
        results <- rbindlist(batch_results)
        setorder(results, tissue, phenotype_id, ensg, xqtl_type)
    }

    results[, reduced := n_before - n_after]

    cat(sprintf(
        " Before (original CS)                   : %d loci\n",
        sum(results$n_before)
    ))
    cat(sprintf(
        " After (shared variant or r\u00b2 > %.2f)    : %d loci\n",
        R2_THRESH,
        sum(results$n_after)
    ))
    cat(sprintf(
        " Collapsed                       : %d loci (%.1f%% reduction)\n",
        sum(results$reduced),
        100 * sum(results$reduced) / sum(results$n_before)
    ))

    fwrite(
        results,
        paste0(dirname(ld_tmp_dir), "/ld_adjusted_loci_results.tsv"),
        sep = "\t"
    )

    ## Per-tissue grouped bar
    before_label <- "Before (original CS)"
    after_label <- sprintf(
        "After (shared variant or r\u00b2 > %.2f)",
        R2_THRESH
    )
    plot_labels <- c(before = before_label, after = after_label)
    tissue_tbl <- results[,
        .(
            before = sum(n_before),
            after = sum(n_after),
            collapsed = sum(reduced),
            pct_reduc = round(100 * sum(reduced) / sum(n_before), 1)
        ),
        keyby = .(xqtl_type, tissue)
    ]

    ts_long <- melt(
        tissue_tbl,
        id.vars = c("tissue", "xqtl_type"),
        measure.vars = c("before", "after"),
        variable.name = "Method",
        value.name = "n"
    )
    ts_long[,
        Method := factor(
            plot_labels[as.character(Method)],
            levels = plot_labels
        )
    ]

    ggplot(ts_long, aes(reorder(tissue, -n), n, fill = Method)) +
        geom_col(position = position_dodge(0.82), width = 0.78) +
        scale_fill_manual(
            values = setNames(c("#46b1c9", "#d94b4e"), plot_labels)
        ) +
        # scale_y_continuous(expand = expansion(c(0, .20))) +
        labs(
            title = "Per-tissue comparison",
            x = "",
            y = "Number of independent loci",
            fill = NULL
        ) +
        theme_pub() +
        theme(
            axis.text.x = element_text(angle = 40, hjust = 1),
            legend.position = "top",
            legend.direction = "horizontal"
        )

    ggsave(
        paste0(out_figure_dir, "ld_adjusted_loci_comparison.pdf"),
        width = 7,
        height = 5
    )

    100 * mean(tissue_tbl$collapsed / tissue_tbl$before)
})
