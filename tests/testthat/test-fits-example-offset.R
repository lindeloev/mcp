if (Sys.getenv("MCP_TEST_LEVEL") != "release") testthat::skip("Time-consuming example fit recovery tests are only run when MCP_TEST_LEVEL='release'.")
testthat::skip_if_not_installed("vdiffr")
testthat::test_that("mcp example negbinomial", {
  test_mcp_example("negbinomial")
})

