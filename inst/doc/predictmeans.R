## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", message = FALSE, warning = FALSE,
                      fig.width = 7, fig.height = 4.5)

## ----echo = FALSE, out.width = "100%", fig.alt = "From a fitted model to the report: diagnostics, tests, means and contrasts, variance components, then tables and plots"----
knitr::include_graphics("../man/figures/workflow.webp")

## -----------------------------------------------------------------------------
library(predictmeans)
Oats <- as.data.frame(nlme::Oats)
Oats$nitro <- factor(Oats$nitro)
fm <- lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = Oats)

## -----------------------------------------------------------------------------
pm <- predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "tukey")
summary(pm)
advice(pm)

## -----------------------------------------------------------------------------
head(pm$means)
head(pm$pairs)

## -----------------------------------------------------------------------------
head(as.data.frame(pm, what = "pairs"), 3)

## -----------------------------------------------------------------------------
ggplot2::autoplot(pm)
ggplot2::autoplot(pm, type = "pvalue")

## -----------------------------------------------------------------------------
ggplot2::autoplot(pm, type = "bar")
ggplot2::autoplot(pm, type = "ci", data = TRUE)

## -----------------------------------------------------------------------------
tb <- pm_publish(pm, caption = "Grain yield (bushels/acre).")
tb

## -----------------------------------------------------------------------------
tb <- pm_publish_header(tb, estimate = "Yield")
pm_inline(tb, "Victory:0.6", "{estimate} bushels/acre (95% CI {conf.low} to {conf.high})")

## ----fig.width = 3.35, fig.height = 2.8---------------------------------------
fig <- pm_figure(ggplot2::autoplot(pm, type = "bar", letters = TRUE), width = "single")
fig

## -----------------------------------------------------------------------------
pm_equation(fm)

## -----------------------------------------------------------------------------
Oats2 <- transform(Oats, nitro = as.numeric(as.character(nitro)))
fv <- lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = Oats2)
eq <- pm_equation(fv, type = "by")
eq
pm_publish(eq)

## -----------------------------------------------------------------------------
# Satterthwaite df
pm_s <- predictmeans(fm, "Variety", df_method = "Satterthwaite")
summary(pm_s)
# SAS DDFM=CONTAIN (containment) df, with unadjusted standard errors
pm_c <- predictmeans(fm, "Variety", df_method = "containment")
summary(pm_c)
rbind(Satterthwaite = pm_s$means$df[1], containment = pm_c$means$df[1])

## -----------------------------------------------------------------------------
predictmeans(fm, "nitro", weights = "proportional")$means

## -----------------------------------------------------------------------------
data(Drug)
fm_glm <- glm(cbind(R, N - R) ~ Drug + log10Dose, family = binomial, data = Drug)
predictmeans(fm_glm, "Drug", adj = "none")$means

