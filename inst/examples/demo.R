# Run after installation with Rscript inst/examples/demo.R
library(MODtest)

local({
    z <- mod_sample(K = 2, n = 24, p = 3, case = 1, seed = 17)
    a <- mod_test(z$x, z$group, B = 99, seed = 21)
    b <- ca_mod_test(z$x, z$group, seed = 22)
    stopifnot(a$tau == b$tau, all(is.finite(c(a$statistic, b$statistic))))
    print(data.frame(method = c("MOD", "CA-MOD"),
                     statistic = c(a$statistic, b$statistic),
                     p.value = c(a$p.value, b$p.value), row.names = NULL))

    # Inspect the extended regression grid in Table S.10.
    extended <- mod_designs("S.10")
    print(extended[, c("K", "n", "p", "reps")])

    # Supply the factors alone. The fit includes and retains each group intercept.
    reg <- mod_sample(K = 6, n = 180, p = 3, case = 1, setting = "II", seed = 23)
    adj <- leverage_residuals(reg$y, reg$group, reg$W)
    shifted <- leverage_residuals(reg$y + 5, reg$group, reg$W)
    stopifnot(isTRUE(all.equal(adj, reg$x)),
              max(abs(shifted - adj - 5)) < 1e-10)
    print(mod_test(adj, reg$group, B = 99L, seed = 25))
    print(ca_mod_test(adj, reg$group, seed = 24))
})
