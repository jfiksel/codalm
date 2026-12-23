test_that("bootstrap CI works with sequential evaluation", {
    require(gtools)
    require(future)
    set.seed(123)
    x <- rdirichlet(100, rep(1, 2))
    y <- rdirichlet(100, rep(1, 3))
    oplan <- plan("list")
    ci <- codalm_ci(y, x, nboot = 100)
    B_est <- codalm(y, x)
    B_ci_L <- ci$ci_L
    expect_true(is.matrix(B_ci_L))
    expect_true(mean(B_ci_L >= 0) == 1)
    expect_true(isTRUE(all.equal(dim(B_ci_L), c(2,3))))
    expect_true(mean(B_ci_L <= B_est) == 1)

    B_ci_U <- ci$ci_U
    expect_true(is.matrix(B_ci_U))
    expect_true(mean(B_ci_U >= 0) == 1)
    expect_true(isTRUE(all.equal(dim(B_ci_U), c(2,3))))
    expect_true(mean(B_ci_U >= B_est) == 1)
    expect_true(isTRUE(all.equal(plan("list"), oplan)))
})
test_that("bootstrap CI works with multisession evaluation", {
    require(gtools)
    require(future)
    set.seed(123)
    x <- rdirichlet(100, rep(1, 2))
    y <- rdirichlet(100, rep(1, 3))
    oplan <- plan("list")
    ci <- codalm_ci(y, x, nboot = 100, parallel = TRUE, strategy = 'multisession',
                    ncpus = 2)
    B_est <- codalm(y, x)
    B_ci_L <- ci$ci_L
    expect_true(is.matrix(B_ci_L))
    expect_true(mean(B_ci_L >= 0) == 1)
    expect_true(isTRUE(all.equal(dim(B_ci_L), c(2,3))))
    expect_true(mean(B_ci_L <= B_est) == 1)

    B_ci_U <- ci$ci_U
    expect_true(is.matrix(B_ci_U))
    expect_true(mean(B_ci_U >= 0) == 1)
    expect_true(isTRUE(all.equal(dim(B_ci_U), c(2,3))))
    expect_true(mean(B_ci_U >= B_est) == 1)
    expect_true(isTRUE(all.equal(plan("list"), oplan)))
})
test_that("bootstrap CI handles single-core limits and rejects invalid ncpus", {
    require(gtools)
    require(future)
    set.seed(123)
    x <- rdirichlet(20, rep(1, 2))
    y <- rdirichlet(20, rep(1, 3))
    oplan <- plan("list")
    old_opts <- options(
        parallelly.availableCores.methods = "mc.cores",
        mc.cores = 1L
    )
    on.exit(options(old_opts), add = TRUE)
    ci <- codalm_ci(y, x, nboot = 2, parallel = TRUE, strategy = 'multisession')
    expect_true(is.matrix(ci$ci_L))
    expect_true(isTRUE(all.equal(plan("list"), oplan)))
    expect_error(codalm_ci(y, x, nboot = 2, parallel = TRUE, ncpus = 0))
    expect_true(isTRUE(all.equal(plan("list"), oplan)))
})
test_that("bootstrap CI avoids double-omitting cores when parallelly.availableCores.omit is set", {
    require(gtools)
    require(future)
    set.seed(123)
    x <- rdirichlet(20, rep(1, 2))
    y <- rdirichlet(20, rep(1, 3))
    oplan <- plan("list")
    old_opts <- options(
        parallelly.availableCores.methods = "mc.cores",
        mc.cores = 4L,
        parallelly.availableCores.omit = 1L
    )
    on.exit(options(old_opts), add = TRUE)
    captured <- new.env(parent = emptyenv())
    suppressMessages(trace(
        "plan",
        where = asNamespace("codalm"),
        tracer = bquote({
            dots <- list(...)
            if (!is.null(dots[["workers"]])) {
                assign("workers", as.integer(dots[["workers"]]), envir = .(captured))
            }
        }),
        print = FALSE
    ))
    on.exit(suppressMessages(untrace("plan", where = asNamespace("codalm"))), add = TRUE)
    ci <- codalm_ci(y, x, nboot = 2, parallel = TRUE, strategy = 'multisession')
    expect_true(is.matrix(ci$ci_L))
    expect_equal(captured$workers, 3L)
    expect_true(isTRUE(all.equal(plan("list"), oplan)))
})
