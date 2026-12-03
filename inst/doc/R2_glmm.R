## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", message = FALSE, warning = FALSE)

## -----------------------------------------------------------------------------
library(predictmeans)
data(Body_length)
fm <- lmer(BodyL ~ Treatment + Habitat + Sex + (1 | Population/Container),
           data = Body_length)
R2_model(fm)

