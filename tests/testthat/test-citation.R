test_that("the startup message and the article citation agree", {
  ref <- utils::readCitationFile(system.file("CITATION", package = "ggNetView"))
  expect_length(ref, 1L)
  expect_identical(ref$year, "2026")
  expect_identical(ref$journal, "Methods in Ecology and Evolution")
  expect_identical(ref$volume, "17")
  expect_identical(ref$pages, "3405--3417")
  expect_identical(ref$doi, "10.1111/2041-210x.70446")

  banner <- utils::capture.output(.onAttach(NULL, "ggNetView"), type = "message")
  text <- gsub("[[:space:]]+", " ", paste(banner, collapse = " "))
  expect_match(text, format(ref, style = "textVersion"), fixed = TRUE)
  expect_match(text, "Liu, Y., & Wang, C. (2026). ggNetView:", fixed = TRUE)
  expect_match(text, "17, 3405\u20133417. https://doi.org/10.1111/2041-210x.70446",
               fixed = TRUE)
})
