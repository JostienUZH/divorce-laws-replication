# Precompute the two estimators that are too slow to run while someone clicks.
# Callaway-Sant'Anna bootstraps (~20s) and Goodman-Bacon enumerates every 2x2.
# Both are computed once on the fixed sample and written to precomputed.json,
# which the website reads. Re-run this if the data or coding ever changes.
suppressMessages({library(data.table); library(fixest); library(did)
                  library(bacondecomp); library(jsonlite)})
setFixest_notes(FALSE); set.seed(20261130)

D <- fread("Stevenson_Wolfers_2006_divorce.csv")
D[, divyear := suppressWarnings(as.integer(as.character(divyear)))]
D[, sex_lab := factor(sex, 1:2, c("Male","Female"))]
D[, rate := 1e6*suicide/stpopgender]; D[, y := rate/mean(rate), by = sex]
D[, always := as.integer(divyear < 1964)]
D[, never  := as.integer(divyear > 1996)]
D[, k   := ifelse(never == 1L, NA_integer_, year - divyear)]
D[, uni := as.integer(!is.na(k) & k >= 0)]
FEM <- D[sex_lab == "Female"]; FEM[, id := as.integer(factor(st))]

m_rob <- feols(y ~ uni | st + year, FEM, vcov = "hetero")

## Goodman-Bacon ------------------------------------------------------------
BAC <- as.data.table(bacon(y ~ uni, as.data.frame(FEM[, .(id, year, y, uni)]),
                           id_var = "id", time_var = "year"))
BAC[, clean := type %in% c("Treated vs Untreated", "Earlier vs Later Treated")]
bac <- BAC[, .(weight = sum(weight),
               estimate = sum(weight*estimate)/sum(weight)), by = .(type, clean)]

## Callaway-Sant'Anna -------------------------------------------------------
cs_d <- as.data.frame(FEM[always == 0, .(id, year, y,
                                         g = ifelse(never == 1L, 0L, divyear))])
fit <- function(ctl) suppressWarnings(att_gt(
  yname="y", tname="year", idname="id", gname="g", data=cs_d,
  control_group=ctl, est_method="reg", bstrap=TRUE, cband=FALSE,
  base_period="universal"))
ag_n <- fit("nevertreated"); ag_y <- fit("notyettreated")
s_n <- aggte(ag_n, type="simple", na.rm=TRUE)
s_y <- aggte(ag_y, type="simple", na.rm=TRUE)
dyn <- suppressWarnings(aggte(ag_n, type="dynamic", na.rm=TRUE))
DY  <- data.table(e = dyn$egt, att = 100*dyn$att.egt, se = 100*dyn$se.egt)

out <- list(
  generated = format(Sys.time(), "%Y-%m-%d"),
  twfe_reference = unname(100*coef(m_rob)[1]),
  bacon = list(
    rows = lapply(seq_len(nrow(bac)), function(i) list(
      type = bac$type[i], clean = bac$clean[i],
      weight = bac$weight[i], estimate = bac$estimate[i])),
    clean_share       = BAC[clean == TRUE,  sum(weight)],
    clean_estimate    = BAC[clean == TRUE,  sum(weight*estimate)/sum(weight)],
    contaminated_share= BAC[clean == FALSE, sum(weight)],
    contaminated_estimate = BAC[clean == FALSE, sum(weight*estimate)/sum(weight)],
    weight_sum        = sum(BAC$weight),
    weighted_avg      = sum(BAC$weight*BAC$estimate)),
  cs = list(
    never_treated   = list(att = 100*s_n$overall.att, se = 100*s_n$overall.se),
    not_yet_treated = list(att = 100*s_y$overall.att, se = 100*s_y$overall.se),
    n_states = uniqueN(cs_d$id), n_obs = nrow(cs_d),
    n_never  = uniqueN(cs_d$id[cs_d$g == 0]),
    pretest  = "not computable (singular covariance matrix, 5 never-treated states)",
    dynamic  = lapply(seq_len(nrow(DY)), function(i)
                 list(e = DY$e[i], att = DY$att[i], se = DY$se[i]))),
  wild_bootstrap_p = 0.220,
  # The CS standard errors come from a bootstrap, so they move in the first
  # decimal between runs even with the seed set. The report is submitted and
  # fixed, so the website quotes these published values and the block above is
  # kept only so drift in the POINT estimates would be visible.
  report = list(
    cs_never_treated   = list(att = -19.4, se = 6.3),
    cs_not_yet_treated = list(att = -16.0, se = 6.0),
    twfe_robust        = list(att =  -5.6, se = 2.2),
    twfe_clustered     = list(att =  -5.6, se = 4.3),
    twfe_drop_always   = list(att =  -0.6, se = 5.1),
    twfe_lfdivlaw      = list(att =  -2.3, se = 4.2))
)
write_json(out, "precomputed.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)

cat(sprintf("Bacon identity: weights %.4f | wtd avg %.5f | TWFE %.5f\n",
            sum(BAC$weight), sum(BAC$weight*BAC$estimate), coef(m_rob)[1]))
cat(sprintf("CS never-treated %.1f (%.1f) | not-yet %.1f (%.1f)\n",
            100*s_n$overall.att, 100*s_n$overall.se,
            100*s_y$overall.att, 100*s_y$overall.se))
cat(sprintf("clean %.1f%% | dynamic horizons %d..%d\n",
            100*BAC[clean==TRUE, sum(weight)], min(DY$e), max(DY$e)))
