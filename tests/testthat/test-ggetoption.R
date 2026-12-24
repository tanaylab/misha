test_that(".ggetOption() with a default gives the option when it is set and the default when it is not", {
    withr::local_options(list(.misha.test.option = NULL))
    expect_identical(.ggetOption(".misha.test.option", "default"), "default")
    expect_null(.ggetOption(".misha.test.option", NULL))

    # a value that is FALSE, zero or empty is still the option's value
    for (value in list(FALSE, 0L, "", character(0), list())) {
        withr::local_options(list(.misha.test.option = value))
        expect_identical(.ggetOption(".misha.test.option", "default"), value)
    }
})
