probit_effects_at_zero <- function(mediator, outcome, sims) {
    mediator.coef <- mvtnorm::rmvnorm(sims, coef(mediator), vcov(mediator))
    df <- df.residual(mediator)
    mediator.sd <- sqrt(1 / rgamma(sims, shape = df / 2,
                                   rate = df * sigma(mediator)^2 / 2))
    outcome.coef <- mvtnorm::rmvnorm(sims, coef(outcome), vcov(outcome))
    mediator.effect <- outcome.coef[, "emo"]
    outcome.coef <- outcome.coef[, colnames(outcome.coef) != "emo", drop = FALSE]

    m <- model.matrix(mediator)
    y <- model.matrix(outcome)[, colnames(outcome.coef), drop = FALSE]
    probability <- function(outcome.treat, mediator.treat) {
        m[, "treat"] <- mediator.treat
        y[, "treat"] <- outcome.treat
        mediator.mean <- m %*% t(mediator.coef)
        eta <- y %*% t(outcome.coef) + sweep(mediator.mean, 2, mediator.effect, "*")
        # Marginalize the normal mediator distribution in the probit link.
        pnorm(sweep(eta, 2, sqrt(1 + (mediator.effect * mediator.sd)^2), "/"))
    }
    p00 <- probability(0, 0)
    p01 <- probability(0, 1)
    p10 <- probability(1, 0)
    p11 <- probability(1, 1)
    c(d0 = mean(p01 - p00), d1 = mean(p11 - p10),
      z0 = mean(p10 - p00), z1 = mean(p11 - p01))
}

check_probit_effects_at_zero <- function(mediator, outcome) {
    sims <- 50
    set.seed(1)
    fit <- mediate(mediator, outcome, treat = "treat", mediator = "emo", sims = 10)
    set.seed(42)
    sens <- medsens(fit, rho.by = 0.5, sims = sims, effect.type = "both")
    observed <- vapply(sens[c("d0", "d1", "z0", "z1")],
                       function(effect) effect[sens$rho == 0], numeric(1))
    set.seed(42)
    expect_equal(observed, probit_effects_at_zero(mediator, outcome, sims))
}

test_that("probit sensitivity effects match marginal predictions at zero correlation", {
    data("framing", package = "mediation", envir = environment())
    mediator <- lm(emo ~ treat, data = framing)
    outcome <- glm(cong_mesg ~ treat + emo, data = framing, family = binomial("probit"))

    check_probit_effects_at_zero(mediator, outcome)
})

test_that("probit sensitivity uses matching coefficients when covariates are reordered", {
    data("framing", package = "mediation", envir = environment())
    mediator <- lm(emo ~ treat + age, data = framing)
    outcome <- glm(cong_mesg ~ emo + age + treat, data = framing,
                   family = binomial("probit"))

    check_probit_effects_at_zero(mediator, outcome)
})

test_that("probit sensitivity identifies nonmatching predictor coefficients", {
    data("framing", package = "mediation", envir = environment())
    mediator <- lm(emo ~ treat + age, data = framing)
    outcome <- glm(cong_mesg ~ emo + I(age^2) + treat, data = framing,
                   family = binomial("probit"))
    set.seed(1)
    fit <- mediate(mediator, outcome, treat = "treat", mediator = "emo", sims = 10)

    expect_error(medsens(fit, rho.by = 0.5, sims = 10), "requires matching coefficients")
})
