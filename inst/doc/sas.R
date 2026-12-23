## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", message = FALSE, warning = FALSE)

## -----------------------------------------------------------------------------
library(predictmeans)
Oats <- as.data.frame(nlme::Oats)
Oats$nitro <- factor(Oats$nitro)
oats_wp <- droplevels(subset(Oats, !(Block == "I" & Variety == "Golden Rain")))
fm <- lmer(yield ~ Variety * nitro + (1 | Block/Variety), data = oats_wp)
dfs <- sapply(c("containment", "between-within", "Satterthwaite", "Kenward-Roger", "KR-expected"),
              function(m) predictmeans(fm, "Variety", df_method = m)$pairs$df)
rownames(dfs) <- c("Golden Rain - Marvellous", "Golden Rain - Victory", "Marvellous - Victory")
round(dfs, 2)

## -----------------------------------------------------------------------------
data(harvey_lsmeans)
fh <- lmer(adg ~ line + damage + weanage + (1 | line:sire), data = harvey_lsmeans)
anova(fh)
ph <- predictmeans(fh, "line", adj = "none")
summary(ph)
ph$means[, c("line", "weanage", "estimate", "std.error", "df")]
ph$pairs[, c("level1", "level2", "estimate", "std.error", "df", "p.value")]

