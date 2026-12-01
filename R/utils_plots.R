#' Open a Graphics Device
#'
#' Opens a graphics device with cm-based sizing.
#'
#' @param format Character. One of "png", "tiff", "jpeg", "pdf", "svg".
#' @param file Character. Output file path.
#' @param width Numeric. Width in cm.
#' @param height Numeric. Height in cm.
#' @param dpi Integer. Resolution in DPI.
#' @keywords internal
open_plot_device <- function(file, format = "png",
                             width = 15, height = 10, dpi = 300) {
    switch(
        format,
        png = grDevices::png(
            filename = file,
            width = width,
            height = height,
            units = "cm",
            res = dpi
        ),
        tiff = grDevices::tiff(
            filename = file,
            width = width,
            height = height,
            units = "cm",
            res = dpi,
            compression = "lzw"
        ),
        jpeg = grDevices::jpeg(
            filename = file,
            width = width,
            height = height,
            units = "cm",
            res = dpi,
            quality = 100
        ),
        pdf = grDevices::pdf(
            file = file,
            width = width / 2.54,
            height = height / 2.54
        ),
        svg = grDevices::svg(
            filename = file,
            width = width / 2.54,
            height = height / 2.54
        ),
        stop("Unsupported plot format: ", format, call. = FALSE)
    )
}


#' Write a Plot to Disk
#'
#' Saves either a ggplot/patchwork object or a drawing function.
#'
#' @param plot The plot object to save, or a zero-argument drawing function.
#' @param file Character. Output file path.
#' @param format Character. One of "png", "tiff", "jpeg", "pdf", "svg".
#' @param width Numeric. Width in cm.
#' @param height Numeric. Height in cm.
#' @param dpi Integer. Resolution in DPI.
#' @keywords internal
write_plot_file <- function(plot, file, format = "png",
                            width = 15, height = 10, dpi = 300) {
    if (is.null(plot)) {
        stop("No plot is available to download yet.", call. = FALSE)
    }
    format <- tolower(trimws(as.character(format %||% "png")[[1L]]))
    if (!format %in% c("png", "tiff", "jpeg", "pdf", "svg")) {
        stop("Unsupported plot format: ", format, call. = FALSE)
    }
    width <- suppressWarnings(as.numeric(width[[1L]]))
    height <- suppressWarnings(as.numeric(height[[1L]]))
    dpi <- suppressWarnings(as.numeric(dpi[[1L]]))
    if (length(width) != 1L || !is.finite(width) || width <= 0) {
        stop("Plot width must be a positive number.", call. = FALSE)
    }
    if (length(height) != 1L || !is.finite(height) || height <= 0) {
        stop("Plot height must be a positive number.", call. = FALSE)
    }
    if (length(dpi) != 1L || !is.finite(dpi) || dpi <= 0) {
        stop("Plot resolution (DPI) must be a positive number.", call. = FALSE)
    }

    if (is.function(plot)) {
        open_plot_device(
            file = file,
            format = format,
            width = width,
            height = height,
            dpi = dpi
        )
        on.exit(grDevices::dev.off(), add = TRUE)
        plot()
    } else if (identical(format, "svg") && !requireNamespace("svglite", quietly = TRUE)) {
        open_plot_device(
            file = file,
            format = "svg",
            width = width,
            height = height,
            dpi = dpi
        )
        on.exit(grDevices::dev.off(), add = TRUE)
        print(plot)
    } else {
        ggplot2::ggsave(
            filename = file,
            plot = plot,
            width = width,
            height = height,
            units = "cm",
            dpi = dpi,
            device = format
        )
    }

    invisible(file)
}


#' Sanitize Gene or Label Names for Portable Filenames
#'
#' Replaces path separators and special characters so filenames cannot traverse
#' directories or fail across Linux, macOS, and Windows filesystems, while
#' keeping names unique within the bundle.
#'
#' @param values Character vector of labels (e.g. gene symbols).
#' @return Character vector of unique, filesystem-safe filename tokens.
#' @keywords internal
make_safe_filename_tokens <- function(values) {
    cleaned <- gsub("[^A-Za-z0-9._-]+", "_", as.character(values))
    cleaned <- gsub("^[._-]+|[._-]+$", "", cleaned)
    cleaned[!nzchar(cleaned)] <- "feature"
    make.unique(cleaned, sep = "_")
}


#' Create a Flat ZIP Archive Without External `zip` Binary
#'
#' Uses `zip::zipr()` (pure C/libzip) so ZIP bundles work reliably in minimal
#' Docker images and on Windows without requiring a system `zip` executable.
#'
#' @param zipfile Character. Destination `.zip` path.
#' @param files Character vector of file paths to include.
#' @return Invisibly, `zipfile`.
#' @keywords internal
create_flat_zip <- function(zipfile, files) {
    files <- files[file.exists(files)]
    if (!length(files)) {
        stop("No files were generated to include in the archive.", call. = FALSE)
    }
    if (requireNamespace("zip", quietly = TRUE)) {
        zip::zipr(zipfile = zipfile, files = files, mode = "cherry-pick")
    } else {
        status <- utils::zip(zipfile = zipfile, files = files, flags = "-j")
        if (!identical(as.integer(status), 0L) || !file.exists(zipfile)) {
            stop("Could not create ZIP archive (install the R 'zip' package).", call. = FALSE)
        }
    }
    invisible(zipfile)
}


#' Save Plot with Configurable Options
#'
#' Wrapper around ggsave/device-based saving with support for
#' multiple formats and configurable resolution.
#'
#' @param plot The plot object to save, or a zero-argument drawing function.
#' @param filename Character. Output filename (without extension).
#' @param format Character. One of "png", "tiff", "jpeg", "pdf", "svg".
#' @param width Numeric. Width in cm.
#' @param height Numeric. Height in cm.
#' @param dpi Integer. Resolution in DPI.
#' @param path Character. Directory to save in. Defaults to current directory.
#' @return The file path of the saved plot (invisibly).
#' @keywords internal
save_plot <- function(plot, filename, format = "png",
                      width = 15, height = 10, dpi = 300,
                      path = ".") {

    if (!dir.exists(path)) {
        dir.create(path, recursive = TRUE)
    }

    full_path <- file.path(path, paste0(filename, ".", format))
    write_plot_file(
        plot = plot,
        file = full_path,
        format = format,
        width = width,
        height = height,
        dpi = dpi
    )
}


#' Create a Download Handler for Plots
#'
#' Factory function that creates a Shiny downloadHandler for plots
#' with user-configurable format, size, and resolution.
#'
#' @param plot_reactive A reactive expression that returns the plot.
#' @param filename_base Character. Base filename (no extension).
#' @param input The Shiny input object.
#' @param prefix Character. Prefix for input IDs (e.g., "p1" matches
#'   "p1_height", "p1_width", "p1_res", "p1_format").
#' @return A \code{\link[shiny]{downloadHandler}}.
#' @keywords internal
plot_download_handler <- function(plot_reactive, filename_base, input, prefix) {

    shiny::downloadHandler(
        filename = function() {
            fmt <- tolower(trimws(as.character(input[[paste0(prefix, "_format")]] %||% "png")[[1L]]))
            if (!fmt %in% c("png", "tiff", "jpeg", "pdf", "svg")) {
                fmt <- "png"
            }
            paste0(filename_base, "_", Sys.Date(), ".", fmt)
        },
        content = function(file) {
            plt <- tryCatch(plot_reactive(), error = function(e) NULL)
            if (is.null(plt)) {
                msg <- "Nothing to download yet: generate the plot first."
                shiny::showNotification(msg, type = "warning", duration = 8)
                stop(msg, call. = FALSE)
            }
            fmt <- input[[paste0(prefix, "_format")]] %||% "png"
            w   <- suppressWarnings(as.numeric(input[[paste0(prefix, "_width")]]))
            h   <- suppressWarnings(as.numeric(input[[paste0(prefix, "_height")]]))
            res <- suppressWarnings(as.numeric(input[[paste0(prefix, "_res")]]))
            if (length(w) != 1L || !is.finite(w) || w <= 0 ||
                length(h) != 1L || !is.finite(h) || h <= 0 ||
                length(res) != 1L || !is.finite(res) || res <= 0) {
                msg <- "Enter positive numbers for plot width, height, and resolution before downloading."
                shiny::showNotification(msg, type = "error", duration = 10)
                stop(msg, call. = FALSE)
            }

            write_plot_file(
                plot = plt,
                file = file,
                format = fmt,
                width = w,
                height = h,
                dpi = res
            )
        }
    )
}


#' Custom Spinner Wrapper
#'
#' Wraps a UI element with a loading spinner.
#'
#' @param ui_element A Shiny UI element.
#' @param hide_ui Logical. Whether to hide the UI while loading.
#' @return The UI element wrapped with a spinner.
#' @keywords internal
with_spinner <- function(ui_element, hide_ui = FALSE) {
    shinycssloaders::withSpinner(
        ui_element,
        type = 4,
        color = "#6366f1",
        size = 0.75,
        hide.ui = hide_ui
    )
}
