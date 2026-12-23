test_that("independence test works with sequential evaluation", {
    require(gtools)
    require(future)
    set.seed(123)
    x <- rdirichlet(100, rep(1, 3))
    y <- rdirichlet(100, rep(1,3))
    oplan <- plan("list")
    p <- codalm_indep_test(y, x)
    expect_true(p > .05)
    expect_true(isTRUE(all.equal(plan("list"), oplan)))
})
test_that("independence test works with multisession evaluation", {
    require(gtools)
    require(future)
    set.seed(123)
    x <- rdirichlet(100, rep(1, 3))
    y <- rdirichlet(100, rep(1,3))
    oplan <- plan("list")
    p <- codalm_indep_test(y, x, parallel = TRUE, strategy = 'multisession', ncpus = 2)
    expect_true(isTRUE(all.equal(plan("list"), oplan)))
})
test_that("independence test handles single-core limits and rejects invalid ncpus", {
    require(gtools)
    require(future)
    set.seed(123)
    x <- rdirichlet(20, rep(1, 3))
    y <- rdirichlet(20, rep(1, 3))
    oplan <- plan("list")
    old_opts <- options(
        parallelly.availableCores.methods = "mc.cores",
        mc.cores = 1L
    )
    on.exit(options(old_opts), add = TRUE)
    p <- codalm_indep_test(y, x, nperms = 2, parallel = TRUE, strategy = 'multisession')
    expect_true(is.numeric(p) && length(p) == 1)
    expect_true(isTRUE(all.equal(plan("list"), oplan)))
    expect_error(codalm_indep_test(y, x, nperms = 2, parallel = TRUE, ncpus = 0))
    expect_true(isTRUE(all.equal(plan("list"), oplan)))
})
test_that("independence test avoids double-omitting cores when parallelly.availableCores.omit is set", {
    require(gtools)
    require(future)
    set.seed(123)
    x <- rdirichlet(20, rep(1, 3))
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
    p <- codalm_indep_test(y, x, nperms = 2, parallel = TRUE, strategy = 'multisession')
    expect_true(is.numeric(p) && length(p) == 1)
    expect_equal(captured$workers, 3L)
    expect_true(isTRUE(all.equal(plan("list"), oplan)))
})

