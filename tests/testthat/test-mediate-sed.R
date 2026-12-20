test_that("a constant outcome has zero bootstrap mediation effects", {
    data <- expand.grid(treat = 0:1, mediator = 0:1, replicate = 1:50)
    data$outcome <- 1

    set.seed(1)
    fit <- mediate.sed("outcome", "mediator", "treat", data,
                      SI = TRUE, boot = TRUE, sims = 100)

    expect_equal(c(fit$d0, fit$d1), c(0, 0))
    expect_equal(unname(fit$d0.ci), c(0, 0))
    expect_equal(unname(fit$d1.ci), c(0, 0))
})
