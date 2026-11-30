# Example for the public SPT interface on the first METABRIC outer fold.
library(SPT)
clinical_input_dir <- Sys.getenv("SPT_CLINICAL_DATA", file.path("output", "clinical_inputs"))
cohort <- function(name) {
  path <- file.path(clinical_input_dir, paste0(name, ".csv"))
  if (!file.exists(path)) stop("Missing clinical input: ", path, ". See data/README.md to rebuild the cohort tables.")
  d <- read.csv(path)
  d$node <- factor(d$node, levels=c("0","1-3","4+"))
  d$grade <- factor(d$grade, levels=1:3)
  d
}
s <- cohort("SCAN-B")
t <- cohort("METABRIC")
split <- read.csv("data/outer_split.csv")
fold <- split$fold[!is.na(split$target_row)]
source_formula <- ~ node + grade + er + pr + her2 +
                    s(age, k=10, bs="ts") + s(size, k=10, bs="ts")
target_formula <- ~ node + grade + er + pr + her2 +
                    s(age, k=5, bs="ts") + s(size, k=5, bs="ts")
source_model <- spt_source(s, "Y", "delta", source_formula, "gam", horizon=36)
train <- t[fold!=1, ]
train$source_risk <- predict(source_model, train)
external <- spt_external_source(function(x) x$source_risk, "source_risk", horizon=36)
fit <- spt_fit(train, "Y", "delta", 36, target_formula, external, tau=.5)
risk <- predict(fit, t[fold==1, ])
stopifnot(length(risk)==sum(fold==1), all(is.finite(risk)))
print(head(risk))
