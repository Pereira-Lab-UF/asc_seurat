#' Explain how Docker data paths map into the app.
#'
#' @param workdir Character. The app working directory used for relative paths.
#' @return A Shiny UI fragment.
#' @keywords internal
data_path_help <- function(workdir = ascseurat_workdir()) {
    tagList(
        tags$div(
            class = "alert alert-warning asc-path-mount-note",
            icon("circle-info", class = "me-1"),
            tags$strong("Docker path note: "),
            "The app can only read folders that were mounted when Docker started. ",
            "A path on your computer is not automatically visible inside the container. ",
            "For mounted data, enter a path such as ",
            tags$code("data/sample_name"),
            "."
        ),
        tags$details(
            class = "asc-collapse-panel asc-path-help",
            tags$summary(
                class = "asc-collapse-summary",
                icon("terminal", class = "me-2"),
                "Show Docker path setup"
            ),
            tags$div(
                class = "asc-collapse-body",
                tags$p(
                    "Start Docker from the folder that contains your sample folders:"
                ),
                tags$pre(
                    tags$code(
                        paste(
                            'cd "/path/to/folder/that/contains/your/data"',
                            "docker run --rm -p 3838:3838 \\",
                            '  -v "$PWD:/home/ascseurat/data:ro" \\',
                            "  pereiralabbio/asc-seurat:3",
                            sep = "\n"
                        )
                    )
                ),
                tags$p(
                    "Then enter paths relative to the app, for example ",
                    tags$code("data/sample_name"),
                    ". Each sample path should point to its own 10X folder containing ",
                    tags$code("matrix.mtx"),
                    ", ",
                    tags$code("barcodes.tsv"),
                    ", and ",
                    tags$code("genes.tsv"),
                    " or ",
                    tags$code("features.tsv"),
                    "."
                ),
                tags$p(
                    class = "text-muted small mb-0",
                    "Relative paths start from ",
                    tags$code(workdir),
                    ". To use normal host paths instead, mount your home directory at the same path with ",
                    tags$code('-v "$HOME:$HOME:ro"'),
                    "."
                )
            )
        )
    )
}

#' Numeric Input for Plot Height
#' @param id Input ID.
#' @param value Default value in cm.
#' @keywords internal
input_plot_height <- function(id, value = 15) {
    numericInput(id, "Height (cm)", step = 0.5, value = value)
}

#' Numeric Input for Plot Width
#' @param id Input ID.
#' @param value Default value in cm.
#' @keywords internal
input_plot_width <- function(id, value = 15) {
    numericInput(id, "Width (cm)", step = 0.5, value = value)
}

#' Select Input for Plot Resolution
#' @param id Input ID.
#' @keywords internal
input_plot_res <- function(id) {
    selectInput(id, "Resolution (DPI)",
                choices = c("100", "200", "300", "400", "500", "600"),
                selected = "300")
}

#' Select Input for Plot Format
#' @param id Input ID.
#' @keywords internal
input_plot_format <- function(id) {
    selectInput(id, "File type",
                choices = list("png" = "png", "tiff" = "tiff",
                               "jpeg" = "jpeg", "pdf" = "pdf", "svg" = "svg"),
                selected = "png")
}

#' Plot Download Options Card
#'
#' Creates a bslib card containing all download options for a plot.
#'
#' @param prefix Character. Prefix for all input IDs.
#' @param download_id Character. ID for the download button.
#' @param height_default Numeric. Default height in cm.
#' @param width_default Numeric. Default width in cm.
#' @param ns Namespace function for module-scoped inputs.
#' @param plot_choices Optional named character vector/list of plot choices.
#' @param plot_selected Optional default selected plot choice.
#' @param plot_label Character. Label for the optional plot-choice selector.
#' @return A bslib card UI element.
#' @keywords internal
card_plot_download <- function(prefix, download_id,
                               height_default = 10,
                               width_default = 15,
                               ns = identity,
                               plot_choices = NULL,
                               plot_selected = NULL,
                               plot_label = "Plot to download") {
    plot_selector <- NULL
    if (!is.null(plot_choices)) {
        if (is.null(plot_selected)) {
            plot_selected <- unname(unlist(plot_choices, use.names = FALSE))[[1]]
        }
        plot_selector <- selectInput(
            ns(paste0(prefix, "_plot_choice")),
            plot_label,
            choices = plot_choices,
            selected = plot_selected
        )
    }

    bslib::card(
        class = "asc-download-options-card",
        bslib::card_body(
            tags$details(
                class = "asc-collapse-panel asc-download-options",
                tags$summary(
                    class = "asc-collapse-summary",
                    icon("download", class = "me-2"),
                    "Download options"
                ),
                tags$div(
                    class = "asc-download-options-body",
                    plot_selector,
                    input_plot_height(ns(paste0(prefix, "_height")), value = height_default),
                    input_plot_width(ns(paste0(prefix, "_width")), value = width_default),
                    input_plot_res(ns(paste0(prefix, "_res"))),
                    input_plot_format(ns(paste0(prefix, "_format"))),
                    downloadButton(download_id, "Download Plot", class = "btn-download-soft w-100")
                )
            )
        )
    )
}

#' Download Button with Busy Feedback
#'
#' Prevents repeated clicks while a long-running download is being prepared.
#'
#' @param output_id Download output ID.
#' @param label Button label.
#' @param class CSS class.
#' @param busy_label Label shown while the file is being prepared.
#' @param timeout_ms Optional fallback time in milliseconds before the button is
#'   re-enabled if the browser cancels or does not complete the download request.
#'   Defaults to 600000 ms (10 minutes).
#' @return A download button UI element.
#' @keywords internal
busy_download_button <- function(output_id, label,
                                 class = "btn-download-soft w-100",
                                 busy_label = "Preparing file (large datasets can take several minutes)...",
                                 timeout_ms = 600000L) {
    tagList(
        downloadButton(
            output_id,
            tags$span(class = "asc-download-label", label),
            class = paste(class, "asc-busy-download"),
            `data-busy-label` = busy_label,
            `data-busy-timeout` = timeout_ms
        ),
        tags$script(HTML("
(function() {
  function restoreDownloadButton(el) {
    if (!el) return;
    if (el.ascDownloadTimer) {
      clearTimeout(el.ascDownloadTimer);
      el.ascDownloadTimer = null;
    }
    delete el.dataset.ascPending;
    el.classList.remove('asc-download-busy');
    el.removeAttribute('aria-busy');
    var spinner = el.querySelector('.asc-download-spinner');
    if (spinner) spinner.remove();
    var iconEl = el.querySelector('i.fa, i.fas, i.far, svg.fa-download');
    if (iconEl) iconEl.style.display = '';
    var labelEl = el.querySelector('.asc-download-label');
    if (labelEl && el.dataset.originalLabel !== undefined) {
      labelEl.textContent = el.dataset.originalLabel;
    }
  }

  function restoreAllDownloadButtons() {
    document.querySelectorAll('a.asc-busy-download.asc-download-busy, a.asc-busy-download[data-asc-pending]').forEach(restoreDownloadButton);
  }

  function markDownloadBusy(el) {
    if (!el || el.classList.contains('asc-download-busy')) return;
    var labelEl = el.querySelector('.asc-download-label');
    if (labelEl && el.dataset.originalLabel === undefined) {
      el.dataset.originalLabel = labelEl.textContent;
    }
    var busyLabel = el.dataset.busyLabel || 'Preparing download...';
    el.classList.add('asc-download-busy');
    el.setAttribute('aria-busy', 'true');
    var iconEl = el.querySelector('i.fa, i.fas, i.far, svg.fa-download');
    if (iconEl) iconEl.style.display = 'none';
    if (!el.querySelector('.asc-download-spinner')) {
      var sp = document.createElement('span');
      sp.className = 'spinner-border spinner-border-sm me-2 asc-download-spinner';
      sp.setAttribute('role', 'status');
      sp.setAttribute('aria-hidden', 'true');
      el.insertBefore(sp, el.firstChild);
    }
    if (labelEl) {
      labelEl.textContent = busyLabel;
    }
    var timeout = parseInt(el.dataset.busyTimeout || '0', 10);
    if (timeout > 0) {
      el.ascDownloadTimer = setTimeout(function() {
        restoreDownloadButton(el);
      }, timeout);
    }
  }

  function registerDownloadMessageHandler() {
    if (window.ascDownloadHandlerRegistered) return;
    if (window.Shiny && typeof Shiny.addCustomMessageHandler === 'function') {
      window.ascDownloadHandlerRegistered = true;
      Shiny.addCustomMessageHandler('ascDownloadReady', function(message) {
        if (message && message.id) {
          restoreDownloadButton(document.getElementById(message.id));
        }
      });
    }
  }

  if (!window.ascDownloadBusyInstalled) {
    window.ascDownloadBusyInstalled = true;

    // Bubble-phase listener + macrotask deferral lets the browser finish native
    // <a download> activation before we update the button DOM or icon visibility
    // (critical for Safari/WebKit, Firefox, and embedded viewers).
    document.addEventListener('click', function(event) {
      var el = event.target && event.target.closest ? event.target.closest('a.asc-busy-download') : null;
      if (!el) return;
      if (el.classList.contains('asc-download-busy') || el.dataset.ascPending === '1') {
        event.preventDefault();
        event.stopImmediatePropagation();
        return;
      }
      if (event.defaultPrevented || event.button !== 0 ||
          event.metaKey || event.ctrlKey || event.shiftKey || event.altKey) {
        return;
      }
      if (el.classList.contains('disabled') || el.getAttribute('aria-disabled') === 'true') {
        return;
      }
      var href = (el.getAttribute('href') || '').trim();
      if (!href || href === '#') {
        return;
      }
      registerDownloadMessageHandler();
      el.dataset.ascPending = '1';
      setTimeout(function() {
        if (el.dataset.ascPending === '1') {
          markDownloadBusy(el);
        }
      }, 0);
    }, false);

    document.addEventListener('shiny:connected', registerDownloadMessageHandler);
    document.addEventListener('shiny:sessioninitialized', function() {
      registerDownloadMessageHandler();
      restoreAllDownloadButtons();
    });
    document.addEventListener('shiny:disconnected', restoreAllDownloadButtons);
    if (window.jQuery) {
      window.jQuery(document).on('shiny:connected', registerDownloadMessageHandler);
      window.jQuery(document).on('shiny:sessioninitialized', function() {
        registerDownloadMessageHandler();
        restoreAllDownloadButtons();
      });
      window.jQuery(document).on('shiny:disconnected', restoreAllDownloadButtons);
    }
  }

  registerDownloadMessageHandler();
})();
"))
    )
}

#' Step Card
#'
#' Creates a styled card for an analysis step with a header, body, and an
#' optional "next step" hint footer.
#'
#' @param title Character. Title for the step.
#' @param ... UI elements for the card body.
#' @param id Optional card ID.
#' @param full_screen Logical. Allow full-screen viewing.
#' @param next_step Optional character. If supplied, a muted footer is appended
#'   with a right-pointing arrow and this text to guide the user toward the
#'   next action (e.g. "Proceed to Step 3: Normalization").
#' @return A bslib card.
#' @keywords internal
step_card <- function(title, ..., id = NULL, full_screen = FALSE,
                      next_step = NULL) {
    footer_el <- if (!is.null(next_step)) {
        bslib::card_footer(
            class = "text-muted small text-end",
            icon("arrow-right", class = "me-1"),
            next_step
        )
    } else {
        NULL
    }

    bslib::card(
        id = id,
        full_screen = full_screen,
        bslib::card_header(tags$h4(title), class = "bg-primary text-white"),
        bslib::card_body(
            class = "p-3",
            ...
        ),
        footer_el
    )
}

#' Action Button (Styled)
#'
#' A styled action button consistent with the v3 theme.
#'
#' @param id Input ID.
#' @param label Button label.
#' @param icon An optional icon.
#' @param class CSS class. Defaults to "btn-primary".
#' @keywords internal
action_btn <- function(id, label, icon = NULL, class = "btn-primary") {
    actionButton(id, label = label, icon = icon,
                 class = paste("btn-block", class))
}

#' Select Normalization Method
#' @param id Input ID.
#' @keywords internal
input_norm_method <- function(id) {
    radioButtons(id,
                 "Normalization method",
                 choices = list("LogNormalize" = "lognorm",
                                "SCTransform v2" = "sctransform"),
                 selected = "lognorm")
}

#' Select Statistical Test for DE
#' @param id Input ID.
#' @keywords internal
input_de_test <- function(id) {
    tests <- c("wilcox", "bimod", "roc", "t")
    # MAST is optional; offer it only when it is installed.
    if (nzchar(system.file(package = "MAST"))) {
        tests <- c(tests, "MAST")
    }
    shinyWidgets::pickerInput(
        inputId = id,
        label = "Statistical test",
        choices = tests,
        selected = "wilcox",
        multiple = FALSE
    )
}

#' File Input for Markers List
#' @param id Input ID.
#' @keywords internal
input_markers_file <- function(id) {
    tagList(
        fileInput(id,
                  label = "Upload marker gene list",
                  accept = c("text/csv", ".csv", "text/tsv", ".tsv",
                             "text/comma-separated-values",
                             "text/tab-separated-values")),
        preserve_file_input_scroll_js(id)
    )
}


#' Preserve Scroll Position Around File Input Dialogs
#'
#' @param id Input ID.
#' @keywords internal
preserve_file_input_scroll_js <- function(id) {
    tags$script(HTML(sprintf("
        (function() {
            var fileId = %s;
            var key = 'ascseurat-file-scroll-y-' + fileId;
            var activeKey = 'ascseurat-file-scroll-active';

            function fileContainer() {
                var input = document.getElementById(fileId);
                return input && input.closest ? input.closest('.shiny-input-container') : null;
            }

            function isFileInputClick(target) {
                var container = fileContainer();
                return !!(container && target && container.contains(target));
            }

            function rememberScroll() {
                var y = window.scrollY || document.documentElement.scrollTop || 0;
                window.sessionStorage.setItem(key, String(y));
                window.sessionStorage.setItem(activeKey, key);
            }

            function restoreScroll() {
                if (window.sessionStorage.getItem(activeKey) !== key) return;
                var y = window.sessionStorage.getItem(key);
                if (y === null) return;
                y = parseInt(y, 10);
                if (!Number.isFinite(y)) return;
                window.scrollTo({ top: y, left: 0, behavior: 'auto' });
            }

            function restoreSoon() {
                window.setTimeout(restoreScroll, 0);
                window.setTimeout(restoreScroll, 75);
                window.setTimeout(restoreScroll, 250);
            }

            document.addEventListener('mousedown', function(event) {
                if (isFileInputClick(event.target)) rememberScroll();
            }, true);

            document.addEventListener('click', function(event) {
                if (isFileInputClick(event.target)) rememberScroll();
            }, true);

            document.addEventListener('change', function(event) {
                if (event.target && event.target.id === fileId) {
                    rememberScroll();
                    restoreSoon();
                }
            }, true);
        })();
    ", shQuote(id))))
}

#' Mitochondrial Gene Regex Input
#' @param id Input ID.
#' @param value Default regex pattern.
#' @keywords internal
input_mito_regex <- function(id, value = "") {
    textInput(
        id,
        label = "Mitochondrial gene pattern (regex)",
        value = value,
        placeholder = "Optional, e.g. ^MT-"
    )
}

#' Compact Fingerprint for a Seurat Object or Analysis Result
#'
#' Computes a lightweight string token identifying the current state of an
#' object or module result without retaining strong references to large
#' expression matrices in memory.
#'
#' @param x Object to summarize.
#' @return A length-1 character fingerprint.
#' @keywords internal
object_state_fingerprint <- function(x) {
    if (is.null(x)) {
        return("null")
    }
    if (inherits(x, "Seurat")) {
        cells <- tryCatch(colnames(x), error = function(e) character())
        feats <- tryCatch(rownames(x), error = function(e) character())
        idents <- tryCatch(as.character(SeuratObject::Idents(x)), error = function(e) character())
        assays <- tryCatch(names(x@assays), error = function(e) character())
        def_assay <- tryCatch(SeuratObject::DefaultAssay(x), error = function(e) "")
        reducts <- tryCatch(names(x@reductions), error = function(e) character())
        meta <- tryCatch(x[[]], error = function(e) data.frame())
        meta_cols <- colnames(meta)
        ident_sig <- if (length(idents)) {
            tbl <- table(idents, useNA = "ifany")
            paste0(
                paste(names(tbl), as.integer(tbl), sep = "=", collapse = ";"),
                "|",
                paste(utils::head(idents, 10L), collapse = ","),
                "|",
                paste(utils::tail(idents, 10L), collapse = ",")
            )
        } else {
            ""
        }
        reduct_sig <- if (length(reducts)) {
            paste(vapply(reducts, function(rn) {
                emb <- tryCatch(Seurat::Embeddings(x, rn), error = function(e) NULL)
                if (is.null(emb) || !nrow(emb)) {
                    return(paste0(rn, ":0"))
                }
                idx <- unique(c(1L, max(1L, nrow(emb) %/% 2L), nrow(emb)))
                cols <- seq_len(min(2L, ncol(emb)))
                vals <- suppressWarnings(round(as.numeric(emb[idx, cols, drop = FALSE]), 5))
                paste0(rn, ":", nrow(emb), "x", ncol(emb), ":", paste(vals, collapse = ","))
            }, character(1)), collapse = ";")
        } else {
            ""
        }
        assay_layers <- if (length(assays)) {
            paste(vapply(assays, function(a) {
                ly <- tryCatch(SeuratObject::Layers(x[[a]]), error = function(e) character())
                paste0(a, "[", paste(ly, collapse = ","), "]")
            }, character(1)), collapse = ";")
        } else {
            ""
        }
        cmd_sig <- tryCatch({
            cmds <- x@commands
            if (!length(cmds)) {
                ""
            } else {
                paste(vapply(names(cmds), function(cn) {
                    ts <- tryCatch(as.character(cmds[[cn]]@time.stamp), error = function(e) "")
                    paste0(cn, "@", paste(ts, collapse = ""))
                }, character(1)), collapse = ";")
            }
        }, error = function(e) "")
        attr_sig <- tryCatch({
            attrs <- attributes(x)
            asc_names <- sort(grep("^ascseurat_", names(attrs), value = TRUE))
            if (!length(asc_names)) {
                ""
            } else {
                paste(vapply(asc_names, function(an) {
                    val <- attrs[[an]]
                    paste0(an, "=", paste(as.character(unlist(val, use.names = FALSE)), collapse = ","))
                }, character(1)), collapse = ";")
            }
        }, error = function(e) "")
        cell_sig <- paste0(
            length(cells), "|",
            paste(utils::head(cells, 5L), collapse = ","), "|",
            paste(utils::tail(cells, 5L), collapse = ",")
        )
        feat_sig <- paste0(
            length(feats), "|",
            paste(utils::head(feats, 5L), collapse = ","), "|",
            paste(utils::tail(feats, 5L), collapse = ",")
        )
        return(paste(
            "Seurat",
            cell_sig,
            feat_sig,
            def_assay,
            assay_layers,
            reduct_sig,
            paste(meta_cols, collapse = ","),
            ident_sig,
            cmd_sig,
            attr_sig,
            sep = "::"
        ))
    }
    if (is.data.frame(x)) {
        head_vals <- if (nrow(x) && ncol(x)) {
            paste(as.character(unlist(utils::head(x, 3L), use.names = FALSE)), collapse = ",")
        } else {
            ""
        }
        return(paste("df", nrow(x), ncol(x), paste(colnames(x), collapse = ","), head_vals, sep = "::"))
    }
    if (is.list(x)) {
        nms <- names(x) %||% as.character(seq_along(x))
        parts <- vapply(seq_along(x), function(i) {
            nm <- nms[[i]]
            val <- x[[i]]
            if (is.atomic(val) && length(val) <= 20L) {
                paste0(nm, "=", paste(as.character(val), collapse = ","))
            } else if (inherits(val, "Seurat") || is.data.frame(val)) {
                paste0(nm, "=", object_state_fingerprint(val))
            } else {
                paste0(nm, "=", paste(class(val), collapse = "/"), "(", length(val), ")")
            }
        }, character(1))
        return(paste0("list(", paste(parts, collapse = "|"), ")"))
    }
    paste(paste(class(x), collapse = "/"), length(x), paste(utils::head(as.character(x), 10L), collapse = ","), sep = "::")
}
