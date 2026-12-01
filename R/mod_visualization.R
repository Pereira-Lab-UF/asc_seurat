expression_layer_label <- function(layer) {
    switch(
        layer,
        "counts" = "counts",
        "data" = "normalized",
        "scale.data" = "scaled",
        layer
    )
}

ensure_expression_layer <- function(obj, genes, layer = "data") {
    genes <- intersect(unique(genes), rownames(obj))
    if (!identical(layer, "scale.data") || !length(genes)) {
        return(obj)
    }

    assay <- SeuratObject::DefaultAssay(obj)
    scaled_features <- tryCatch(
        if ("scale.data" %in% SeuratObject::Layers(obj[[assay]])) {
            rownames(SeuratObject::LayerData(obj, assay = assay, layer = "scale.data"))
        } else {
            character()
        },
        error = function(e) character()
    )
    missing_features <- setdiff(genes, scaled_features)
    scale_cells <- obj@misc$ascseurat_scale_cells
    if (is.null(scale_cells)) {
        # Without a record of the cells scale.data was computed on, rescale
        # all requested genes together so a plot never mixes two scalings.
        if (length(missing_features)) {
            missing_features <- genes
        }
    } else if (!isTRUE(scale_cells == ncol(obj))) {
        # scale.data was computed on other cells (e.g. before a subset that
        # kept the current clusters), so none of its rows can be reused.
        missing_features <- genes
    }
    if (length(missing_features)) {
        # Scale only the genes that cannot be reused, with the regression
        # used at normalization, so reused rows keep their values.
        regress_vars <- intersect(
            as.character(obj@misc$ascseurat_scale_regress),
            colnames(obj@meta.data)
        )
        # Drop constant / all-NA covariates (e.g. after subsetting to one level),
        # which cause ScaleData's regression to error.
        if (length(regress_vars)) {
            regress_vars <- regress_vars[vapply(regress_vars, function(v) {
                vals <- obj@meta.data[[v]]
                vals <- vals[!is.na(vals)]
                length(unique(vals)) >= 2L
            }, logical(1))]
        }
        if (!length(regress_vars)) {
            regress_vars <- NULL
        }
        scaled_obj <- suppressWarnings(Seurat::ScaleData(
            obj,
            assay = assay,
            features = missing_features,
            vars.to.regress = regress_vars,
            verbose = FALSE
        ))
        scaled <- SeuratObject::LayerData(scaled_obj, assay = assay, layer = "scale.data")
        # Keep only the requested rows; copying the full dense layer is
        # slow and memory heavy on large objects.
        kept <- setdiff(genes, missing_features)
        if (length(kept)) {
            existing <- SeuratObject::LayerData(obj, assay = assay, layer = "scale.data")[kept, , drop = FALSE]
            scaled <- rbind(existing, scaled[, colnames(existing), drop = FALSE])
        }
        suppressWarnings(
            SeuratObject::LayerData(obj, assay = assay, layer = "scale.data") <- scaled
        )
        # Every remaining row now comes from these cells, so a second call on
        # this copy reuses them instead of scaling again.
        obj@misc$ascseurat_scale_cells <- ncol(obj)
    }
    obj
}

fetch_expression_layer <- function(obj, genes, layer = "data") {
    genes <- intersect(unique(genes), rownames(obj))
    if (!length(genes)) {
        stop("None of the selected genes are present in the Seurat object.", call. = FALSE)
    }
    obj <- ensure_expression_layer(obj, genes, layer)

    data <- Seurat::FetchData(
        object = obj,
        vars = genes,
        layer = layer,
        clean = FALSE
    )
    genes <- intersect(genes, colnames(data))
    if (!length(genes)) {
        stop(
            "The selected genes are not available in the ",
            expression_layer_label(layer),
            " expression layer.",
            call. = FALSE
        )
    }

    mat <- as.matrix(data[, genes, drop = FALSE])
    storage.mode(mat) <- "numeric"
    mat
}

visualization_sample_col <- function(obj) {
    candidates <- c("samples", "sample_name", "orig.ident")
    metadata <- obj@meta.data

    for (candidate in candidates) {
        if (!candidate %in% colnames(metadata)) {
            next
        }
        values <- as.character(metadata[[candidate]])
        values <- values[!is.na(values) & nzchar(values)]
        if (length(unique(values)) > 1L) {
            return(candidate)
        }
    }

    NULL
}

visualization_sample_values <- function(obj, sample_col) {
    if (is.null(sample_col) || !sample_col %in% colnames(obj@meta.data)) {
        return(NULL)
    }

    values <- as.character(obj@meta.data[[sample_col]])
    names(values) <- rownames(obj@meta.data)
    values[is.na(values) | !nzchar(values)] <- "Unknown"
    values
}

clustered_expression_dot_plot <- function(obj, genes, layer = "data",
                                           sample_col = NULL) {
    obj <- ensure_expression_layer(obj, genes, layer)
    expr_mat <- fetch_expression_layer(obj, genes, layer)
    genes <- colnames(expr_mat)

    assay_layers <- tryCatch(
        names(obj[[SeuratObject::DefaultAssay(obj)]]@layers),
        error = function(e) character()
    )
    pct_layer <- if ("counts" %in% assay_layers) {
        "counts"
    } else {
        "data"
    }
    pct_mat_source <- tryCatch(
        fetch_expression_layer(obj, genes, pct_layer),
        error = function(e) expr_mat
    )
    pct_mat_source <- pct_mat_source[rownames(expr_mat), genes, drop = FALSE]

    idents <- SeuratObject::Idents(obj)
    clusters <- as.character(idents[rownames(expr_mat)])
    clusters[is.na(clusters) | !nzchar(clusters)] <- "Unassigned"
    cluster_levels <- levels(idents)
    cluster_levels <- cluster_levels[cluster_levels %in% clusters]
    if (!length(cluster_levels)) {
        cluster_levels <- sort(unique(clusters))
    }

    sample_values <- visualization_sample_values(obj, sample_col)
    if (!is.null(sample_values)) {
        sample_values <- sample_values[rownames(expr_mat)]
        group_values <- paste(clusters, sample_values, sep = " | ")
        sample_levels <- unique(sample_values)
        group_levels <- as.vector(outer(
            cluster_levels,
            sample_levels,
            paste,
            sep = " | "
        ))
        group_levels <- group_levels[group_levels %in% group_values]
        if (!length(group_levels)) {
            group_levels <- unique(group_values)
        }
        x_label <- "Cluster | Sample"
    } else {
        group_values <- clusters
        group_levels <- cluster_levels
        x_label <- "Cluster"
    }

    # vapply() returns a plain vector when only one gene is plotted.
    avg_mat <- matrix(
        vapply(
            group_levels,
            function(group) {
                colMeans(expr_mat[group_values == group, , drop = FALSE], na.rm = TRUE)
            },
            numeric(length(genes))
        ),
        nrow = length(genes),
        dimnames = list(genes, group_levels)
    )

    pct_mat <- matrix(
        vapply(
            group_levels,
            function(group) {
                colMeans(pct_mat_source[group_values == group, , drop = FALSE] > 0,
                         na.rm = TRUE) * 100
            },
            numeric(length(genes))
        ),
        nrow = length(genes),
        dimnames = list(genes, group_levels)
    )

    order_mat <- avg_mat
    order_mat[!is.finite(order_mat)] <- 0
    gene_order <- rownames(order_mat)
    cluster_order <- colnames(order_mat)
    if (nrow(order_mat) > 1L) {
        gene_order <- rownames(order_mat)[stats::hclust(stats::dist(order_mat))$order]
    }
    if (ncol(order_mat) > 1L) {
        cluster_order <- colnames(order_mat)[stats::hclust(stats::dist(t(order_mat)))$order]
    }

    plot_df <- data.frame(
        gene = rep(rownames(avg_mat), times = ncol(avg_mat)),
        cluster = rep(colnames(avg_mat), each = nrow(avg_mat)),
        avg_exp = as.vector(avg_mat),
        pct_exp = as.vector(pct_mat),
        stringsAsFactors = FALSE
    )
    plot_df$gene <- factor(plot_df$gene, levels = rev(gene_order))
    plot_df$cluster <- factor(plot_df$cluster, levels = cluster_order)

    plot <- ggplot2::ggplot(
        plot_df,
        ggplot2::aes(x = .data$cluster, y = .data$gene)
    ) +
        ggplot2::geom_point(
            ggplot2::aes(size = .data$pct_exp, color = .data$avg_exp),
            alpha = 0.9
        ) +
        ggplot2::scale_size(
            range = c(1.5, 8),
            limits = c(0, 100),
            name = "Percent expressing"
        ) +
        ggplot2::labs(
            x = x_label,
            y = NULL,
            color = paste0("Mean ", expression_layer_label(layer), " expression")
        ) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(
            panel.grid.major = ggplot2::element_line(color = "#e6e0d2", linewidth = 0.3),
            panel.grid.minor = ggplot2::element_blank(),
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
            legend.position = "right"
        )

    if (identical(layer, "scale.data")) {
        plot + ggplot2::scale_color_gradient2(
            low = "#2b6cb0",
            mid = "#f7f7f7",
            high = "#b83232",
            midpoint = 0,
            na.value = "grey85"
        )
    } else {
        plot + ggplot2::scale_color_gradient(
            low = "#f0efe7",
            high = "#087f5b",
            na.value = "grey85"
        )
    }
}

#' Visualization Module — UI
#'
#' @param id Module namespace ID.
#' @param step_number Numeric step number to show in the workflow title.
#' @export
#' @keywords internal
mod_visualization_ui <- function(id, step_number = 6) {
    ns <- NS(id)
    if (is.null(step_number) || !is.finite(step_number)) {
        step_number <- 6L
    }
    step_number <- as.integer(step_number)
    marker_source_choices <- list("Upload file" = "upload")
    marker_source_choices[[paste0(
        "Use de novo marker genes detected in Step ",
        step_number - 1L
    )]] <- "de_results"

    step_card(
        title = paste0("Step ", step_number, ": Gene Expression Visualization"),
        next_step = "Analysis complete! Use Cell-type Annotation or Advanced Plots for deeper exploration.",

        # Gene input
        layout_columns(
            col_widths = c(3, 6, 3),

            # Source selector
            card(
                card_header("Source"),
                card_body(
                    radioButtons(
                        ns("marker_source"), NULL,
                        choices = marker_source_choices,
                        selected = "upload"
                    )
                )
            ),

            # Gene controls (adapts to source)
            card(
                card_header("Gene controls"),
                card_body(
                    # Upload mode
                    conditionalPanel(
                        condition = sprintf("input['%s'] == 'upload'", ns("marker_source")),
                        input_markers_file(ns("markers_file")),
                        selectInput(ns("header_opt"), "File has header?",
                                    choices = c("Yes", "No"), selected = "Yes"),
                        action_btn(ns("load_markers"), "Load Markers", icon = icon("upload")),
                        tags$small(class = "text-muted d-block mt-1",
                                   "Format: one gene per row; optional 2nd column for group."),
                        conditionalPanel(
                            condition = sprintf("input['%s'] > 0", ns("load_markers")),
                            tags$hr(),
                            with_spinner(uiOutput(ns("group_select"))),
                            with_spinner(uiOutput(ns("upload_gene_count_ui"))),
                            with_spinner(uiOutput(ns("gene_select")))
                        )
                    ),
                    # DE results mode
                    conditionalPanel(
                        condition = sprintf("input['%s'] == 'de_results'", ns("marker_source")),
                        with_spinner(uiOutput(ns("de_cluster_select"))),
                        numericInput(
                            ns("top_n_genes"),
                            "Top N genes (ranked by adj. p-value)",
                            value = 10, min = 1, max = 500, step = 5
                        ),
                        uiOutput(ns("de_genes_preview"))
                    )
                )
            ),

            # Visualize card
            card(
                card_header("Visualize"),
                card_body(
                    radioButtons(ns("slot_selection"),
                                 "Expression values:",
                                 choices = list("Counts" = "counts",
                                                "Normalized" = "data",
                                                 "Scaled" = "scale.data"),
                                 selected = "data"),
                    uiOutput(ns("sample_split_ui")),
                    tags$hr(),
                    action_btn(ns("show_expression"), "Show Expression Plots",
                               icon = icon("chart-area")),
                    uiOutput(ns("plot_refresh_prompt"))
                )
            )
        ),

        # Clustered dot plot
        conditionalPanel(
            condition = sprintf("output['%s'] == 'true'", ns("plots_requested")),
            tags$hr(),
            layout_columns(
                col_widths = c(9, 3),
                card(
                    card_header("Clustered Dot Plot"),
                    card_body(
                        class = "plot-container plot-container-wide",
                        with_spinner(uiOutput(ns("clustered_dot_plot_ui")))
                    )
                ),
                card_plot_download("hm", ns("download_heatmap"),
                                   height_default = 15, width_default = 20,
                                   ns = ns)
            )
        ),

        # Feature + violin plots
        conditionalPanel(
            condition = sprintf("output['%s'] == 'true'", ns("plots_requested")),
            tags$hr(),
            card(
                card_header("Feature Plots"),
                card_body(
                    class = "plot-container plot-container-wide",
                    with_spinner(uiOutput(ns("feature_plots")))
                )
            ),
            card(
                card_header("Violin Plots"),
                card_body(
                    class = "plot-container plot-container-wide",
                    with_spinner(uiOutput(ns("violin_plots")))
                )
            ),
            layout_columns(
                col_widths = c(8, 4),
                card_plot_download("feat", ns("download_features"),
                                   height_default = 10, width_default = 14,
                                   ns = ns),
                card(
                    card_header("Per-gene bundle"),
                    card_body(
                        downloadButton(ns("download_per_gene"),
                                       "Download per-gene bundle (zip)",
                                       class = "btn-download-soft w-100")
                    )
                )
            )
        )
    )
}


#' Visualization Module — Server
#'
#' @param id Module namespace ID.
#' @param seurat_obj Reactive clustered Seurat object.
#' @param markers_de Optional reactive returning the markers data frame from
#'   the DE module (Step 5). When supplied, users can select genes directly
#'   from DE results instead of uploading a file.
#' @param de_step_number Numeric DE step number to use in user messages.
#' @export
#' @keywords internal
mod_visualization_server <- function(id,
                                     seurat_obj,
                                     markers_de = NULL,
                                     de_step_number = 5) {
    moduleServer(id, function(input, output, session) {
        ns <- session$ns
        setBookmarkExclude(c("markers_file"))
        de_step_label <- paste0("Step ", de_step_number)
        plot_request <- reactiveVal(NULL)
        # Clicks up to the last reset do not bring the cleared plots back.
        cleared_clicks <- 0
        clear_plot_request <- function() {
            cleared_clicks <<- input$show_expression %||% 0
            plot_request(NULL)
        }

        plot_width <- function(output_id, fallback = 1100) {
            width <- session$clientData[[sprintf(
                "output_%s_width",
                session$ns(output_id)
            )]]
            if (is.null(width) || !is.finite(width) || width < 250) {
                fallback
            } else {
                width
            }
        }

        expression_obj <- reactive({
            req(seurat_obj())
            obj <- seurat_obj()
            if ("RNA" %in% names(obj@assays)) {
                SeuratObject::DefaultAssay(obj) <- "RNA"
            }
            obj
        })

        # NULL while the upstream is req()-blocked, so the plots are also
        # cleared when the object stops being available.
        upstream_obj <- reactive(tryCatch(seurat_obj(), error = function(e) NULL))
        # ignoreInit skips the first value, so record it here.
        last_obj <- isolate(upstream_obj())
        observeEvent(upstream_obj(), {
            if (identical(upstream_obj(), last_obj)) {
                return(NULL)
            }
            last_obj <<- upstream_obj()
            clear_plot_request()
        }, ignoreInit = TRUE, ignoreNULL = FALSE)

        # NULL when there are no DE results (not run yet, cleared, or a
        # re-run that found no markers).
        available_markers_de <- reactive({
            if (is.null(markers_de)) {
                return(NULL)
            }
            df <- tryCatch(markers_de(), error = function(e) NULL)
            if (is.null(df) || nrow(df) == 0) NULL else df
        })
        observeEvent(available_markers_de(), {
            if (is.null(available_markers_de()) &&
                identical(plot_request()$source, "de_results")) {
                clear_plot_request()
            }
        }, ignoreInit = TRUE, ignoreNULL = FALSE)

        # Load marker gene list (upload path)
        markers_data <- eventReactive(input$load_markers, {
            if (is.null(input$markers_file) || !nzchar(input$markers_file$datapath %||% "")) {
                showNotification(
                    "Upload a marker gene file before loading markers.",
                    type = "warning",
                    duration = 8
                )
                return(NULL)
            }
            has_header <- identical(input$header_opt, "Yes")
            df <- tryCatch(
                read_uploaded_table(
                    input$markers_file$datapath,
                    header = has_header,
                    stringsAsFactors = FALSE
                ),
                error = function(e) {
                    showNotification(
                        paste0("Could not read marker file: ", conditionMessage(e)),
                        type = "error",
                        duration = 10
                    )
                    NULL
                }
            )
            if (is.null(df) || !ncol(df)) {
                return(NULL)
            }
            df[[1]] <- trimws(as.character(df[[1]]))
            df <- df[!is.na(df[[1]]) & nzchar(df[[1]]), , drop = FALSE]
            rownames(df) <- NULL
            if (!nrow(df)) {
                showNotification(
                    "The uploaded marker file did not contain any gene names.",
                    type = "warning",
                    duration = 8
                )
                return(NULL)
            }
            df
        })

        rank_de_markers <- function(df) {
            if (!is.data.frame(df) || nrow(df) <= 1L) {
                return(df)
            }
            genes <- if ("gene" %in% colnames(df)) as.character(df$gene) else rownames(df)
            if ("p_val_adj" %in% colnames(df)) {
                lfc <- if ("avg_log2FC" %in% colnames(df)) {
                    suppressWarnings(abs(as.numeric(df$avg_log2FC)))
                } else {
                    rep(0, nrow(df))
                }
                lfc[!is.finite(lfc)] <- -Inf
                ord <- order(df$p_val_adj, -lfc, genes, na.last = TRUE)
                return(df[ord, , drop = FALSE])
            }
            if ("max_p_val_adj" %in% colnames(df)) {
                lfc_cols <- grep("_avg_log2FC$", colnames(df), value = TRUE)
                mean_lfc <- if (length(lfc_cols)) {
                    apply(df[, lfc_cols, drop = FALSE], 1, function(v) {
                        v <- suppressWarnings(abs(as.numeric(v)))
                        if (all(!is.finite(v))) -Inf else mean(v[is.finite(v)])
                    })
                } else {
                    rep(0, nrow(df))
                }
                ord <- order(df$max_p_val_adj, -mean_lfc, genes, na.last = TRUE)
                return(df[ord, , drop = FALSE])
            }
            if ("myAUC" %in% colnames(df)) {
                auc <- suppressWarnings(as.numeric(df$myAUC))
                auc[!is.finite(auc)] <- -Inf
                diff_val <- if ("avg_diff" %in% colnames(df)) {
                    suppressWarnings(abs(as.numeric(df$avg_diff)))
                } else {
                    rep(0, nrow(df))
                }
                diff_val[!is.finite(diff_val)] <- -Inf
                ord <- order(-auc, -diff_val, genes, na.last = TRUE)
                return(df[ord, , drop = FALSE])
            }
            df
        }

        available_uploaded_genes <- reactive({
            req(markers_data())
            genes <- markers_data()[[1]]
            if (!is.null(input$selected_group) && input$selected_group != "All" &&
                ncol(markers_data()) >= 2) {
                group_values <- trimws(as.character(markers_data()[[2]]))
                genes <- markers_data()[[1]][group_values == input$selected_group]
            }
            genes <- unique(genes[nzchar(genes)])
            if (!is.null(expression_obj())) {
                genes <- intersect(genes, rownames(expression_obj()))
            }
            genes
        })

        output$group_select <- renderUI({
            req(markers_data())
            if (ncol(markers_data()) >= 2) {
                groups <- unique(trimws(as.character(markers_data()[[2]])))
                groups <- groups[!is.na(groups) & nzchar(groups)]
                selectInput(ns("selected_group"), "Gene group:",
                            choices = c("All", groups), selected = "All")
            }
        })

        output$upload_gene_count_ui <- renderUI({
            genes <- available_uploaded_genes()
            n_genes <- length(genes)
            req(n_genes > 0)
            numericInput(
                ns("upload_gene_count"),
                "Number of genes to select",
                value = n_genes,
                min = 1,
                max = n_genes,
                step = 1
            )
        })

        output$gene_select <- renderUI({
            genes <- available_uploaded_genes()
            if (!length(genes)) {
                return(tags$p(
                    class = "text-muted small mb-0",
                    "None of the uploaded genes match features in the current Seurat object."
                ))
            }
            n_select <- input$upload_gene_count %||% length(genes)
            n_select <- suppressWarnings(as.integer(n_select))
            if (!is.finite(n_select)) {
                n_select <- length(genes)
            }
            n_select <- max(1L, min(length(genes), n_select))
            genes <- head(genes, n_select)
            checkboxGroupInput(ns("selected_genes"), "Select genes:",
                               choices = genes, selected = genes, inline = TRUE)
        })

        # DE results path — cluster selector
        output$de_cluster_select <- renderUI({
            if (is.null(markers_de)) {
                return(tags$p(class = "text-muted small",
                              paste0("Run ", de_step_label, " first to use DE results here.")))
            }
            df <- tryCatch(markers_de(), error = function(e) NULL)
            if (is.null(df) || nrow(df) == 0) {
                return(tags$p(class = "text-muted small",
                              paste0("No markers yet - run ", de_step_label, " first.")))
            }
            if ("cluster" %in% colnames(df)) {
                clusters <- sort(unique(as.character(df$cluster)))
                selectInput(ns("de_cluster"), "Cluster:", choices = clusters)
            } else {
                tags$p(class = "text-muted small",
                       "Results are not split by cluster - all markers will be used.")
            }
        })

        top_n_message <- "Top N genes must be a whole number of at least 1."
        # Returns NA for an invalid Top N (an emptied numericInput arrives as NA).
        top_n_value <- function() {
            n <- suppressWarnings(as.numeric(input$top_n_genes %||% 10))
            if (length(n) != 1L || !is.finite(n) || n < 1 || n != round(n)) {
                return(NA_real_)
            }
            n
        }

        # DE results path — preview of selected genes
        output$de_genes_preview <- renderUI({
            if (is.null(markers_de)) return(NULL)
            df <- tryCatch(markers_de(), error = function(e) NULL)
            if (is.null(df) || nrow(df) == 0) return(NULL)

            if ("cluster" %in% colnames(df) && !is.null(input$de_cluster)) {
                df <- df[as.character(df$cluster) == input$de_cluster, , drop = FALSE]
            }
            df <- rank_de_markers(df)
            n_top <- top_n_value()
            validate(need(!is.na(n_top), top_n_message))
            n <- min(n_top, nrow(df))
            genes <- df$gene[seq_len(n)]
            if (!is.null(expression_obj())) {
                genes <- intersect(genes, rownames(expression_obj()))
            }
            req(length(genes) > 0)
            tags$div(
                class = "mt-2",
                tags$p(class = "text-muted small mb-1",
                       paste0(length(genes), " genes selected:")),
                tags$p(class = "small font-monospace text-break",
                       paste(genes, collapse = ", "))
            )
        })

        # Active genes — unified reactive for both paths
        active_genes <- reactive({
            if (isTRUE(input$marker_source == "de_results")) {
                req(!is.null(markers_de))
                df <- tryCatch(markers_de(), error = function(e) NULL)
                req(!is.null(df), nrow(df) > 0)

                if ("cluster" %in% colnames(df) && !is.null(input$de_cluster)) {
                    df <- df[as.character(df$cluster) == input$de_cluster, , drop = FALSE]
                }
                df <- rank_de_markers(df)
                n_top <- top_n_value()
                req(!is.na(n_top))
                n <- min(n_top, nrow(df))
                genes <- df$gene[seq_len(n)]
                if (!is.null(expression_obj())) {
                    genes <- intersect(genes, rownames(expression_obj()))
                }
                genes
            } else {
                genes <- input$selected_genes
                if (is.null(genes) || !length(genes)) {
                    genes <- available_uploaded_genes()
                    n_select <- input$upload_gene_count %||% length(genes)
                    n_select <- suppressWarnings(as.integer(n_select))
                    if (!is.finite(n_select)) {
                        n_select <- length(genes)
                    }
                    n_select <- max(1L, min(length(genes), n_select))
                    genes <- head(genes, n_select)
                }
                req(length(genes) > 0)
                genes
            }
        })

        current_expression_selection <- reactive({
            req(expression_obj(), active_genes())
            genes <- intersect(active_genes(), rownames(expression_obj()))
            req(length(genes) > 0)
            list(
                genes = genes,
                slot = input$slot_selection %||% "data",
                split_by_sample = isTRUE(input$split_by_sample) &&
                    !is.null(sample_split_col()),
                source = input$marker_source %||% "upload"
            )
        })

        sample_split_col <- reactive({
            req(expression_obj())
            visualization_sample_col(expression_obj())
        })

        output$sample_split_ui <- renderUI({
            sample_col <- sample_split_col()
            if (is.null(sample_col)) {
                return(NULL)
            }
            tagList(
                checkboxInput(
                    ns("split_by_sample"),
                    "Split clusters by sample",
                    value = FALSE
                ),
                tags$small(
                    class = "text-muted d-block mt-1",
                    "For integrated data, show each cluster separately for each sample."
                )
            )
        })

        requested_genes <- reactive({
            req(plot_request())
            plot_request()$genes
        })

        requested_slot <- reactive({
            req(plot_request())
            plot_request()$slot
        })

        requested_sample_split_col <- reactive({
            req(plot_request())
            if (!isTRUE(plot_request()$split_by_sample)) {
                return(NULL)
            }
            sample_split_col()
        })

        observeEvent(input$show_expression, {
            if (isTRUE(input$marker_source == "de_results") && is.na(top_n_value())) {
                showNotification(top_n_message, type = "warning", duration = 8)
                return(NULL)
            }
            selection <- tryCatch(current_expression_selection(), error = function(e) NULL)
            if (is.null(selection)) {
                showNotification(
                    paste0(
                        "No genes can be selected for plotting. Run clustering, then load a ",
                        "marker gene list or use the DE results from ", de_step_label,
                        " with genes present in the dataset."
                    ),
                    type = "warning",
                    duration = 8
                )
                return(NULL)
            }
            plot_request(selection)
            showNotification(
                "Generating expression plots. Please wait while the plots render below.",
                type = "message",
                duration = 8
            )
        }, ignoreInit = TRUE)

        observe({
            req((input$show_expression %||% 0) > cleared_clicks)
            if (!is.null(plot_request())) {
                return(NULL)
            }
            # The click observer already warned when nothing can be selected.
            selection <- tryCatch(current_expression_selection(), error = function(e) NULL)
            req(selection)
            plot_request(selection)
        })

        # Plots and their downloads are shown only while there is a request.
        output$plots_requested <- shiny::renderText({
            if (is.null(plot_request())) "false" else "true"
        })
        shiny::outputOptions(output, "plots_requested", suspendWhenHidden = FALSE)

        output$plot_refresh_prompt <- renderUI({
            request <- plot_request()
            if (is.null(request)) {
                return(NULL)
            }
            current <- tryCatch(current_expression_selection(), error = function(e) NULL)
            if (is.null(current)) {
                return(NULL)
            }
            changed <- !identical(current$genes, request$genes) ||
                !identical(current$slot, request$slot) ||
                !identical(current$split_by_sample, request$split_by_sample)
            if (!changed) {
                return(NULL)
            }

            tags$div(
                class = "alert alert-warning small mt-3 mb-0",
                icon("circle-info", class = "me-1"),
                "Selections changed. Click \"Show Expression Plots\" again to update the plots."
            )
        })

        clustered_dot_plot <- reactive({
            req(expression_obj(), requested_genes(), requested_slot())
            obj <- expression_obj()
            genes <- intersect(requested_genes(), rownames(obj))
            req(length(genes) > 0)
            withProgress(message = "Generating clustered dot plot...", value = 0.25, {
                setProgress(0.55, detail = paste(length(genes), "genes"))
                plot <- clustered_expression_dot_plot(
                    obj = obj,
                    genes = genes,
                    layer = requested_slot(),
                    sample_col = requested_sample_split_col()
                )
                setProgress(1)
                plot
            })
        })

        output$clustered_dot_plot_ui <- renderUI({
            req(expression_obj(), requested_genes())
            genes <- intersect(requested_genes(), rownames(expression_obj()))
            height <- max(450, ceiling(length(genes) / 2) * 110)
            plotOutput(
                ns("clustered_dot_plot_render"),
                height = paste0(height, "px"),
                width = "100%"
            )
        })

        draw_clustered_dot_plot <- function() {
            plot_obj <- clustered_dot_plot()
            print(plot_obj)
        }

        output$clustered_dot_plot_render <- renderPlot({
            draw_clustered_dot_plot()
        }, width = function() plot_width("clustered_dot_plot_render"))

        # Feature plots
        output$feature_plots <- renderUI({
            req(expression_obj(), requested_genes())
            genes <- intersect(requested_genes(), rownames(expression_obj()))
            n_genes <- length(genes)
            # Split plots use one row per gene, with one panel per sample.
            n_rows <- if (is.null(requested_sample_split_col())) {
                ceiling(n_genes / 4)
            } else {
                n_genes
            }
            height <- max(350, n_rows * 300)
            plotOutput(
                ns("feature_plot_render"),
                height = paste0(height, "px"),
                width = "100%"
            )
        })

        feature_plot <- reactive({
            req(expression_obj(), requested_genes())
            genes <- intersect(requested_genes(), rownames(expression_obj()))
            req(length(genes) > 0)
            withProgress(message = "Generating feature plots...", value = 0.25, {
                setProgress(0.55, detail = paste(length(genes), "genes"))
                plot_obj <- ensure_expression_layer(
                    expression_obj(),
                    genes,
                    requested_slot()
                )
                # slot reaches Seurat::FeaturePlot; layer sets the colour
                # limits scCustomize computes for split plots.
                feature_args <- list(
                    seurat_object = plot_obj,
                    features = genes,
                    slot = requested_slot(),
                    layer = requested_slot(),
                    na_cutoff = if (identical(requested_slot(), "scale.data")) {
                        NULL
                    } else {
                        1e-09
                    }
                )
                if (!is.null(requested_sample_split_col())) {
                    # scCustomize uses one column per sample and rejects
                    # num_columns larger than the number of samples.
                    feature_args[["split.by"]] <- requested_sample_split_col()
                } else {
                    feature_args[["num_columns"]] <- min(4, max(1, length(genes)))
                }
                plot <- do.call(scCustomize::FeaturePlot_scCustom, feature_args)
                setProgress(1)
                plot
            })
        })

        output$feature_plot_render <- renderPlot({
            feature_plot()
        }, width = function() plot_width("feature_plot_render"))

        # Violin plots
        output$violin_plots <- renderUI({
            req(expression_obj(), requested_genes())
            genes <- intersect(requested_genes(), rownames(expression_obj()))
            n_genes <- length(genes)
            height <- max(350, ceiling(n_genes / 4) * 300)
            plotOutput(
                ns("violin_plot_render"),
                height = paste0(height, "px"),
                width = "100%"
            )
        })

        violin_plot <- reactive({
            req(expression_obj(), requested_genes())
            genes <- intersect(requested_genes(), rownames(expression_obj()))
            req(length(genes) > 0)
            withProgress(message = "Generating violin plots...", value = 0.25, {
                setProgress(0.55, detail = paste(length(genes), "genes"))
                plot_obj <- ensure_expression_layer(
                    expression_obj(),
                    genes,
                    requested_slot()
                )
                violin_args <- list(
                    seurat_object = plot_obj,
                    features = genes,
                    pt.size = 0.1,
                    layer = requested_slot()
                )
                if (!is.null(requested_sample_split_col())) {
                    violin_args[["split.by"]] <- requested_sample_split_col()
                }
                plot <- do.call(scCustomize::VlnPlot_scCustom, violin_args)
                setProgress(1)
                plot
            })
        })

        output$violin_plot_render <- renderPlot({
            violin_plot()
        }, width = function() plot_width("violin_plot_render"))

        output$download_heatmap <- plot_download_handler(
            plot_reactive = reactive(draw_clustered_dot_plot),
            filename_base = "clustered_dot_plot",
            input = input,
            prefix = "hm"
        )

        output$download_features <- plot_download_handler(
            plot_reactive = reactive({
                patchwork::wrap_plots(
                    feature_plot(),
                    violin_plot(),
                    ncol = 1
                )
            }),
            filename_base = "feature_and_violin_plots",
            input = input,
            prefix = "feat"
        )

        output$download_per_gene <- downloadHandler(
            filename = function() paste0("per_gene_plots_", Sys.Date(), ".zip"),
            content = function(file) {
                req(expression_obj(), requested_genes())
                genes <- intersect(requested_genes(), rownames(expression_obj()))
                req(length(genes) > 0)

                tmpdir <- tempfile("ascseurat_per_gene_")
                dir.create(tmpdir)
                on.exit(unlink(tmpdir, recursive = TRUE), add = TRUE)

                withProgress(message = "Generating per-gene plots...",
                             min = 0, max = length(genes), value = 0, {
                    plot_obj <- ensure_expression_layer(
                        expression_obj(),
                        genes,
                        requested_slot()
                    )
                    for (i in seq_along(genes)) {
                        gene <- genes[[i]]
                        feature_args <- list(
                            seurat_object = plot_obj,
                            features = gene,
                            slot = requested_slot(),
                            layer = requested_slot(),
                            na_cutoff = if (identical(requested_slot(), "scale.data")) {
                                NULL
                            } else {
                                1e-09
                            }
                        )
                        if (!is.null(requested_sample_split_col())) {
                            feature_args[["split.by"]] <- requested_sample_split_col()
                        }
                        feature_single <- do.call(
                            scCustomize::FeaturePlot_scCustom,
                            feature_args
                        )

                        violin_args <- list(
                            seurat_object = plot_obj,
                            features = gene,
                            pt.size = 0.1,
                            layer = requested_slot()
                        )
                        if (!is.null(requested_sample_split_col())) {
                            violin_args[["split.by"]] <- requested_sample_split_col()
                        }
                        violin_single <- do.call(
                            scCustomize::VlnPlot_scCustom,
                            violin_args
                        )

                        safe_names <- make_safe_filename_tokens(genes)
                        ggplot2::ggsave(
                            file.path(tmpdir, paste0("feature_", safe_names[[i]], ".png")),
                            feature_single,
                            width = 12,
                            height = 10,
                            units = "cm",
                            dpi = 300
                        )
                        ggplot2::ggsave(
                            file.path(tmpdir, paste0("violin_", safe_names[[i]], ".png")),
                            violin_single,
                            width = 12,
                            height = 10,
                            units = "cm",
                            dpi = 300
                        )
                        setProgress(i, message = paste0("Plotting ", gene, " (",
                                                        i, "/", length(genes), ")"))
                    }
                })

                create_flat_zip(
                    zipfile = file,
                    files = list.files(tmpdir, full.names = TRUE)
                )
            },
            contentType = "application/zip"
        )
    })
}
