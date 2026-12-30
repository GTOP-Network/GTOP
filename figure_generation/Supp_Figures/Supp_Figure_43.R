#==============================================#
# example #
# Supp-Figure-43#
#==============================================#
library(data.table)
library(ggplot2)
library(ggbeeswarm)
library(EnsDb.Hsapiens.v86)
library(patchwork)


setwd(
    "/path/to/GTOP_code/supp/supp_fig43/input"
)

theme_pub <- function(base_size = 12) {
    theme_classic(base_size = base_size) +
        theme(
            ext = element_text(colour = "black"),
            axis.text = element_text(color = "black", size = base_size),
            axis.title = element_text(color = "black", size = base_size),
            axis.line = element_line(
                colour = "black", # Line color
                linewidth = 0.5, # Line thickness
                lineend = "round" # Rounded ends
            ),
            axis.ticks = element_line(color = "black", linewidth = 0.5),
            axis.ticks.length = unit(0.10, "cm"),
            plot.title = element_text(face = "bold", hjust = 0),
            plot.subtitle = element_text(hjust = 0),
            legend.title = element_blank(),
            legend.text = element_text(color = "black", size = base_size),
            plot.margin = margin(5, 8, 5, 5)
        )
}

LD_SCHEME <- c(
    "#e5e5e5",
    "#e5e5e5",
    "#3e70b4",
    "#3f7d1d",
    "orange",
    "red",
    "#A151C8"
)

## track
track_scatter <- function(
    data,
    xrange,
    chr_name,
    index_snp = NULL,
    yvar = "p",
    label = NULL,
    hide_x = FALSE,
    void = FALSE,
    ld_info = NULL,
    label_snp = index_snp
) {
    loc <- locus(
        data = as.data.frame(data),
        yvar = if (yvar == "p") NULL else yvar,
        xrange = xrange,
        seqname = chr_name,
        index_snp = index_snp,
        ens_db = "EnsDb.Hsapiens.v86"
    )
    if (!is.null(ld_info)) {
        loc$data$ld <- ld_info[loc$data$rsid, "R2"]
        loc$data$col <- "transparent"
    }
    y_values <- if (yvar == "p") -log10(data$p) else data[[yvar]]
    y_max <- max(c(0, y_values[is.finite(y_values)]))

    p <- gg_scatter(
        loc,
        pcutoff = FALSE,
        yzero = TRUE,
        size = 2,
        labels = label_snp,
        color = "black",
        legend_pos = "right",
        LD_scheme = LD_SCHEME
    )
    if (!is.null(label)) {
        p <- p +
            annotate(
                "text",
                x = xrange[2] / 1e6,
                y = y_max,
                label = label,
                hjust = "right"
            )
    }
    p <- p +
        guides(
            fill = guide_legend(
                reverse = TRUE,
                override.aes = list(colour = "transparent", stroke = 0)
            )
        )
    p <- if (void) p + theme_void() else p + theme_pub()
    if (hide_x) {
        p <- p + labs(x = "") + theme(axis.text.x = element_blank())
    }
    list(plot = p, locus = loc)
}

## track
track_genes <- function(
    locus_obj,
    gene_symbol,
    highlight_col = "#9d3e23",
    void = FALSE,
    hide_x = FALSE
) {
    p <- gg_genetracks(
        locus_obj,
        highlight = gene_symbol,
        highlight_col = highlight_col
        # filter_gene_name = gene_symbol,
        # filter_gene_biotype = "protein_coding"
    )
    if (void) {
        return(p + theme_void())
    }
    if (hide_x) {
        p <- p +
            labs(x = "") +
            theme(
                axis.text.x = element_blank(),
                axis.ticks.x = element_blank(),
                axis.line.x = element_blank()
            )
    }
    p
}

# Supp.Fig.43:  ---------------------------------------------------
load("supp_fig43_data.RData")
SNP_name <- "rs12633863"
ggplot(
    plot_dt,
    aes(x = tissue, y = TPM, fill = tissue, color = tissue)
) +
    geom_violin(
        scale = "width",
        trim = TRUE,
        width = 0.8,
        alpha = 0.35,
        linewidth = 0.6
    ) +
    geom_boxplot(
        width = 0.15,
        alpha = 0.5,
        linewidth = 0.4,
        outlier.shape = NA
    ) +
    scale_y_continuous(
        expand = expansion(mult = c(0, 0.05))
    ) +
    labs(x = NULL, y = "TPM") +
    theme_pub() +
    theme(
        axis.text.x = element_text(
            angle = -45,
            hjust = 0,
            vjust = 1,
            color = "black"
        ),
        legend.position = "na"
    )

ggplot(
    boxplot_data,
    aes(genotype_label, counts, color = genotype_label)
) +
    geom_boxplot(outlier.shape = NA, width = 0.65) +
    geom_quasirandom(size = 1.5, width = 0.3, alpha = 0.8) +
    facet_wrap(~tissue, ncol = 4, scales = "free_y") +
    scale_color_manual(
        values = c("#6bb8ca", "#daa36d", "#d96c62")
    ) +
    scale_x_discrete(drop = FALSE) +
    labs(x = SNP_name, y = "Normalized junction usage") +
    theme_classic(base_size = 12) +
    theme(
        legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        axis.text = element_text(color = "black"),
        panel.spacing = unit(1, "lines")
    )


library(locuszoomr)

SNP_name <- "rs12633863"
loci_start <- Gallbladder_eQTL_data$pos[which.min(Gallbladder_eQTL_data$p)] -
    100000
loci_end <- Gallbladder_eQTL_data$pos[which.min(Gallbladder_eQTL_data$p)] +
    100000
gene_symbol <- "TM4SF4"
chr_name <- Gallbladder_eQTL_data$chrom[1]

GWAS_track <- track_scatter(
    GWAS_data,
    c(loci_start, loci_end),
    chr_name,
    SNP_name,
    label = "Cholelithiasis",
    hide_x = TRUE,
    ld_info = LD_info
)
gallbladder_track <- track_scatter(
    Gallbladder_eQTL_data,
    c(loci_start, loci_end),
    chr_name,
    SNP_name,
    label = "juQTL | Gallbladder",
    ld_info = LD_info,
    hide_x = FALSE
)

gene_track <- track_genes(gallbladder_track$locus, gene_symbol, hide_x = TRUE)

wrap_plots(
    list(
        GWAS_track$plot,
        gallbladder_track$plot,
        gene_track
    ),
    ncol = 1,
    heights = c(3, 3, 1.2)
)

