## Column names used inside dplyr/arrow expressions are not visible to
## the code analyser; declaring them keeps R CMD check quiet without
## taking a dependency on rlang for .data.
utils::globalVariables(c("qv", "feature_name", "overlaps_nucleus",
                         "nucleus_distance", "cell_id"))
