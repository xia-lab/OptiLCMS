library(OptiLCMS)

addition <- read.csv(
    system.file("lists", "neutraladdition.csv", package = "OptiLCMS"),
    check.names = FALSE
)
loss <- read.csv(
    system.file("lists", "neutralloss.csv", package = "OptiLCMS"),
    check.names = FALSE
)

stopifnot(
    addition[["molecular mass"]][addition$name == "CF3COOH"] == 113.992864,
    loss[["molecular mass"]][loss$name == "H2O"] == 18.01056,
    !any(loss$name == "H20")
)

positive <- OptiLCMS:::calcRules(polarity = "positive")
negative <- OptiLCMS:::calcRules(polarity = "negative")

stopifnot(
    "[M+H+CF3COOH]+" %in% positive$name,
    "[M-H+CF3COOH]-" %in% negative$name,
    abs(positive$massdiff[positive$name == "[M+H+CF3COOH]+"] -
        115.000140) < 1e-6,
    abs(negative$massdiff[negative$name == "[M-H+CF3COOH]-"] -
        112.985588) < 1e-6,
    "[M+H-H2O]+" %in% positive$name,
    !any(grepl("H20", positive$name, fixed = TRUE))
)
