# Extracted from test-allgenome-global.R:40

# prequel ----------------------------------------------------------------------
load_test_db()
with_old_global <- function(expr, env = parent.frame()) {
    expr <- substitute(expr)
    old <- function(e) {
        if (identical(e, quote(.misha$ALLGENOME))) {
            quote(ALLGENOME)
        } else if (is.call(e)) {
            as.call(lapply(e, old))
        } else {
            e
        }
    }
    res <- withCallingHandlers(eval(old(expr), env), warning = function(w) {
        expect_match(conditionMessage(w), "deprecated at version 4.2.0", fixed = TRUE)
        invokeRestart("muffleWarning")
    })
    expect_equal(res, eval(expr, env))
}

# test -------------------------------------------------------------------------
all1d <- gintervals.all()
with_old_global(gextract("test.fixedbin", intervals = .misha$ALLGENOME, iterator = 1e6))
with_old_global(gextract("test.fixedbin", .misha$ALLGENOME, iterator = 1e6))
with_old_global(gextract("test.fixedbin", .misha$ALLGENOME[[1]], iterator = 1e6))
with_old_global(gpartition("test.fixedbin", c(0, 0.1, 1), .misha$ALLGENOME))
with_old_global(gdist("test.fixedbin", c(0, 0.1, 1), .misha$ALLGENOME))
with_old_global(gcor("test.fixedbin", "test.fixedbin", .misha$ALLGENOME, iterator = 1e6))
