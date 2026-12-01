#' Normalization Module - UI
#'
#' @param id Module namespace ID.
#' @export
#' @keywords internal
mod_normalization_ui <- function(id) {
    ns <- NS(id)

    step_card(
        title = "Step 3: Normalization & PCA",
        next_step = "Review the elbow plot, choose the number of PCs, then proceed to Step 4: Clustering",

        layout_columns(
            col_widths = c(4, 4, 4),
            card(
                card_header("Normalization"),
                card_body(
                    input_norm_method(ns("norm_method")),
                    numericInput(
                        ns("n_variable_features"),
                        "Number of variable features",
                        value = 3000, min = 500, max = 10000, step = 500
                    ),
                    conditionalPanel(
                        condition = sprintf("input['%s'] == 'lognorm'", ns("norm_method")),
                        numericInput(
                            ns("scale_factor"),
                            "Scale factor",
                            value = 10000
                        )
                    ),
                    conditionalPanel(
                        condition = sprintf("input['%s'] == 'sctransform'", ns("norm_method")),
                        selectizeInput(
                            ns("vars_to_regress"),
                            "Variables to regress out (optional):",
                            choices = NULL,
                            multiple = TRUE,
                            options = list(
                                placeholder = "e.g. percent.mt"
                            )
                        )
                    )
                )
            ),
            card(
                card_header("Cell-cycle scoring (optional)"),
                card_body(
                    checkboxInput(ns("score_cc"),
                                  "Score cell cycle",
                                  value = FALSE),
                    conditionalPanel(
                        condition = sprintf("input['%s'] == true", ns("score_cc")),
                        selectInput(
                            ns("cc_organism"),
                            "Organism:",
                            choices = c("Human" = "human", "Mouse" = "mouse"),
                            selected = "human"
                        ),
                        checkboxInput(
                            ns("regress_cc"),
                            "Regress out cell-cycle scores during scaling",
                            value = FALSE
                        )
                    )
                )
            ),
            card(
                card_header("Run"),
                card_body(
                    tags$p("Select the normalization method and click Run."),
                    tags$p(
                        tags$strong("LogNormalize:"),
                        "Standard log-normalization."
                    ),
                    tags$p(
                        tags$strong("SCTransform v2:"),
                        "Variance-stabilizing normalization."
                    ),
                    tags$p(
                        class = "text-warning small fw-semibold mb-0",
                        "Apply filters in Step 2, choose No filtering, or apply doublet removal if that option is selected before running Normalization + PCA."
                    ),
                    tags$hr(),
                    action_btn(
                        ns("run_norm"),
                        "Run Normalization + PCA",
                        icon = icon("play")
                    )
                )
            )
        ),

        conditionalPanel(
            condition = sprintf("output['%s'] == 'true'", ns("norm_ready")),
            tags$hr(),
            layout_columns(
                col_widths = c(8, 4),
                card(
                    class = "normalization-elbow-card",
                    card_header("Elbow Plot - Select Number of PCs"),
                    card_body(
                        class = "plot-container plot-container-wide",
                        with_spinner(plotOutput(ns("elbow_plot"), height = "440px", width = "100%"))
                    )
                ),
                card(
                    class = "h-100",
                    card_header("PCA Dimensions"),
                    card_body(
                        numericInput(
                            ns("n_pcs"),
                            "Number of PCs to use for downstream analysis",
                            value = 30, min = 2, max = 50
                        ),
                        tags$p(
                            class = "text-muted",
                            "Choose the number of PCs that capture most ",
                            "of the variance (the 'elbow' in the plot)."
                        ),
                        card_plot_download("pca", ns("download_elbow"), ns = ns)
                    )
                )
            )
        )
    )
}


#' Normalization Module - Server
#'
#' @param id Module namespace ID.
#' @param seurat_obj Reactive Seurat object from QC module.
#' @return A list of reactives with the normalized Seurat object and chosen PCs.
#' @export
#' @keywords internal
mod_normalization_server <- function(id, seurat_obj) {
    moduleServer(id, function(input, output, session) {
        normalized_obj <- reactiveVal(NULL)
        plot_width <- function(output_id, fallback = 1000) {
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

        # Also fires when the QC result becomes unavailable (req-blocked), so a
        # stale normalized object is never passed downstream.
        observeEvent(tryCatch(seurat_obj(), error = function(e) NULL), {
            normalized_obj(NULL)
            obj <- tryCatch(seurat_obj(), error = function(e) NULL)
            if (is.null(obj)) {
                return(invisible(NULL))
            }
            metadata_choices <- grep(
                "^(orig\\.ident|seurat_clusters|RNA_snn)",
                colnames(obj@meta.data),
                invert = TRUE,
                value = TRUE
            )
            updateSelectizeInput(
                session,
                "vars_to_regress",
                choices = metadata_choices,
                server = FALSE
            )
        }, ignoreNULL = FALSE)

        # Reset controls when they become hidden, so the inputs recorded for a
        # run match what is applied.
        observeEvent(input$score_cc, {
            if (!isTRUE(input$score_cc)) {
                updateCheckboxInput(session, "regress_cc", value = FALSE)
            }
        }, ignoreInit = TRUE)

        observeEvent(input$norm_method, {
            if (!identical(input$norm_method, "sctransform")) {
                updateSelectizeInput(session, "vars_to_regress", selected = character(0))
            }
            if (!identical(input$norm_method, "lognorm")) {
                updateNumericInput(session, "scale_factor", value = 10000)
            }
        }, ignoreInit = TRUE)

        output$norm_ready <- shiny::renderText({
            if (is.null(normalized_obj())) "false" else "true"
        })
        shiny::outputOptions(output, "norm_ready", suspendWhenHidden = FALSE)

        observeEvent(input$run_norm, {
            obj_in <- tryCatch(
                isolate(seurat_obj()),
                error = function(e) NULL
            )
            if (is.null(obj_in)) {
                showNotification(
                    ui = tagList(
                        tags$strong("QC choice needed"),
                        tags$div("Apply filters in Step 2, choose No filtering, or apply doublet removal if that option is selected before running Normalization + PCA.")
                    ),
                    type = "warning",
                    duration = 6
                )
                return(invisible(NULL))
            }
            # Hidden controls keep their values, so only pass the ones
            # that are visible for the current choices.
            score_cc <- isTRUE(input$score_cc)
            use_sct <- identical(input$norm_method, "sctransform")
            nfeatures <- input$n_variable_features
            scale_factor <- if (use_sct) 10000 else input$scale_factor %||% 10000
            # A cleared numericInput arrives as NA.
            not_positive <- function(value, min_val = 0) {
                !is.null(value) && (length(value) != 1 || !is.finite(value) || value <= min_val)
            }
            invalid <- c(
                "Number of variable features" = not_positive(nfeatures, min_val = 1),
                "Scale factor" = not_positive(scale_factor, min_val = 0)
            )
            if (any(invalid)) {
                showNotification(
                    paste0(
                        "Enter a positive value for ",
                        paste(names(invalid)[invalid], collapse = " and "),
                        " (at least 2 variable features) before running Normalization + PCA."
                    ),
                    type = "error",
                    duration = 10
                )
                return(invisible(NULL))
            }
            withProgress(message = "Normalizing data...", value = 0.2, {
                obj <- tryCatch(
                    run_normalization(
                        obj = obj_in,
                        method = input$norm_method,
                        nfeatures = nfeatures,
                        scale_factor = scale_factor,
                        vars_to_regress = if (use_sct) input$vars_to_regress else NULL,
                        score_cell_cycle = score_cc,
                        cc_organism = if (!is.null(input$cc_organism)) input$cc_organism else "human",
                        regress_cc = score_cc && isTRUE(input$regress_cc)
                    ),
                    error = function(e) {
                        showNotification(
                            paste0("Normalization failed: ", conditionMessage(e)),
                            type = "error",
                            duration = 12
                        )
                        NULL
                    }
                )
                if (is.null(obj)) {
                    return(invisible(NULL))
                }
                if ("pca" %in% names(obj@reductions)) {
                    max_pcs <- ncol(Seurat::Embeddings(obj, "pca"))
                    current_pcs <- suppressWarnings(as.integer(isolate(input$n_pcs)))
                    new_val <- if (length(current_pcs) != 1L || !is.finite(current_pcs) || current_pcs < 2L) {
                        min(30L, max_pcs)
                    } else {
                        min(current_pcs, max_pcs)
                    }
                    updateNumericInput(session, "n_pcs", value = new_val, max = max_pcs)
                }
                setProgress(1, message = "Normalization complete!")
                normalized_obj(obj)
            })
        })

        output$elbow_plot <- renderPlot({
            req(normalized_obj())
            obj <- normalized_obj()
            req("pca" %in% names(obj@reductions))
            max_dims <- min(50L, ncol(Seurat::Embeddings(obj, "pca")))
            old_par <- graphics::par(no.readonly = TRUE)
            on.exit(graphics::par(old_par), add = TRUE)
            graphics::par(mar = c(4.5, 4.5, 1.5, 1))
            ElbowPlot(obj, ndims = max_dims)
        }, height = function() 440, width = function() plot_width("elbow_plot"))

        output$download_elbow <- plot_download_handler(
            plot_reactive = reactive({
                obj <- normalized_obj()
                req("pca" %in% names(obj@reductions))
                ElbowPlot(obj, ndims = min(50L, ncol(Seurat::Embeddings(obj, "pca"))))
            }),
            filename_base = "elbow_plot",
            input = input,
            prefix = "pca"
        )

        list(
            obj = reactive({
                req(normalized_obj())
                normalized_obj()
            }),
            n_pcs = reactive({
                req(normalized_obj())
                obj <- normalized_obj()
                max_pcs <- if ("pca" %in% names(obj@reductions)) {
                    ncol(Seurat::Embeddings(obj, "pca"))
                } else {
                    50L
                }
                val <- suppressWarnings(as.integer(input$n_pcs))
                if (length(val) != 1L || !is.finite(val) || val < 1L) {
                    return(min(30L, max_pcs))
                }
                min(val, max_pcs)
            })
        )
    })
}
