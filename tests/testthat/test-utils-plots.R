test_that("save_plot writes a non-empty png", {
    plot_obj <- ggplot2::ggplot(mtcars, ggplot2::aes(wt, mpg)) + ggplot2::geom_point()
    out <- tempfile(fileext = ".png")

    ascseurat:::save_plot(
        plot = plot_obj,
        filename = tools::file_path_sans_ext(basename(out)),
        format = "png",
        width = 10,
        height = 8,
        dpi = 150,
        path = dirname(out)
    )

    expect_true(file.exists(out))
    expect_gt(file.info(out)$size, 0)
})

test_that("make_safe_filename_tokens sanitizes slashes and create_flat_zip packs files", {
    tokens <- ascseurat:::make_safe_filename_tokens(c("HLA-A", "Gene/1", "Gene:1", "../bad"))
    expect_false(any(grepl("[/:\\\\]", tokens)))
    expect_equal(length(unique(tokens)), 4L)

    d <- withr::local_tempdir()
    f1 <- file.path(d, "a.txt")
    f2 <- file.path(d, "b.txt")
    writeLines("hello", f1)
    writeLines("world", f2)
    zf <- file.path(d, "bundle.zip")
    ascseurat:::create_flat_zip(zf, c(f1, f2))
    expect_true(file.exists(zf))
    expect_setequal(zip::zip_list(zf)$filename, c("a.txt", "b.txt"))
})

test_that("write_plot_file rejects NULL plot and non-positive dimensions", {
    out <- tempfile(fileext = ".png")
    expect_error(ascseurat:::write_plot_file(NULL, out), "No plot")
    p <- ggplot2::ggplot(mtcars, ggplot2::aes(wt, mpg)) + ggplot2::geom_point()
    expect_error(ascseurat:::write_plot_file(p, out, width = 0), "positive number")
    expect_error(ascseurat:::write_plot_file(p, out, height = NA), "positive number")
    expect_error(ascseurat:::write_plot_file(p, out, dpi = -10), "positive number")
})
