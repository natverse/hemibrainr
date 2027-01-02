test_that("randomwords works offline", {
  # fail if anything tries to use the network
  testthat::local_mocked_bindings(
    GET = function(...) stop("network access"), .package = "httr")
  expect_length(randomwords(3), 3)
  expect_match(randomwords(5, 2, collapse = "_"), "^[^_]+_[^_]+$")
  # more words than there are in the list
  expect_length(randomwords(length(stringr::words) + 1), length(stringr::words) + 1)
})

test_that("say_encouragement does not error", {
  testthat::local_mocked_bindings(
    GET = function(...) stop("network access"), .package = "httr")
  testthat::local_mocked_bindings(
    browseURL = function(...) NULL, .package = "utils")
  expect_message(say_encouragement("GJ"), "\\w")
})
