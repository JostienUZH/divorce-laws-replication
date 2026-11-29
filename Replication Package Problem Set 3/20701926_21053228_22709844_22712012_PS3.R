# Empirical Methods (03VL22MO0010), HS 2026 - Problem Set 3
# Replication of Stevenson & Wolfers (2006), "Bargaining in the Shadow of the
# Law: Divorce Laws and Family Distress", QJE 121(1).
#
# Jostien Bernard Calapes N'toum'Essia (21-053-228)
# Martin Thomas Muhmenthaler (20-701-926)
# Maurin Isler (22-709-844)
# Thibault Schenkel (22-712-012)
#
# How to run: put the csv next to this script (or in a data/subfolder), open
# the folder as an RStudio project and source the file. Nothing to edit, no
# paths to change. Tables print to the console, figures land in figures
#
# Two things to keep in mind when comparing against the paper:
#  - the numbers in the comments below are from the NBER working paper
#    while the data is the 2006 QJE replication package, so small
#    gaps are expected.
#  - Tables 3 and 4 (domestic violence) can't be done at all. They need the
#    1976/1985 Family Violence Surveys (ICPSR 7733 / 9211), which are not in
#    the replication file.


# ---- Setup: packages, data location, formatting helpers --------------------

pkgs <- c("data.table", "fixest", "ggplot2", "bacondecomp", "did")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(data.table); library(fixest); library(ggplot2)
set.seed(20261130); setFixest_notes(FALSE)
dir.create("figures", showWarnings = FALSE)

# Looks for the csv in the obvious places instead of hard-coding one of our
# machines. If you keep the data somewhere else, add the folder to `look`.
csv_path <- function(f = "Stevenson_Wolfers_2006_divorce.csv") {
  look <- c(f, file.path("data", f), file.path("..", f), file.path("..", "data", f))
  if (requireNamespace("here", quietly = TRUE))
    look <- c(look, here::here(f), here::here("data", f))
  found <- look[file.exists(look)]
  if (!length(found))
    stop("Can't find ", f, ". Working directory is ", getwd(),
         ". Put the csv next to the script or in data/.", call. = FALSE)
  normalizePath(found[1])
}

# Everything we report is a percentage change with a standard error, so one
# formatter for the lot. Stars follow the template's table notes.
star <- function(p) ifelse(is.na(p), "",
                    ifelse(p < .01, "***", ifelse(p < .05, "**",
                    ifelse(p < .1, "*", ""))))
fmt  <- function(b, s, p) sprintf("%.1f%s (%.1f)", 100 * b, star(p), 100 * s)


# ---- Data: build the panel, treatment timing, event-time dummies -----------

D <- fread(csv_path())
stopifnot(nrow(D) == 3366L, uniqueN(D$st) == 51L)
D[, divyear  := suppressWarnings(as.integer(as.character(divyear)))]
D[, lfdivlaw := suppressWarnings(as.integer(as.character(lfdivlaw)))]
D[, sex_lab  := factor(sex, 1:2, c("Male", "Female"))]   # 1 = male, 2 = female

# Scaling the rate by its own unweighted mean is the trick that makes every
# coefficient read straight off as a percentage change (paper, footnote 17).
D[, rate := 1e6 * suicide / stpopgender]
D[, y    := rate / mean(rate), by = sex]

D[, always := as.integer(divyear < 1964)]   # 9 states, already unilateral in 1964
D[, never  := as.integer(divyear > 1996)]   # 5 states, never adopt
D[, k      := ifelse(never == 1L, NA_integer_, year - divyear)]
D[, uni    := as.integer(!is.na(k) & k >= 0)]

bin <- function(lo, hi) as.integer(!is.na(D$k) & D$k >= lo & D$k <= hi)
D[, `:=`(lag0 = bin(0, 0), lag1_2 = bin(1, 2), lag3_4 = bin(3, 4),
         lag5_6 = bin(5, 6), lag7_8 = bin(7, 8), lag9_10 = bin(9, 10),
         lag11_12 = bin(11, 12), lag13_14 = bin(13, 14), lag15_16 = bin(15, 16),
         lag17_18 = bin(17, 18), lag19pl = bin(19, 999),
         lead3_4 = bin(-4, -3), lead5_6 = bin(-6, -5), lead7_8 = bin(-8, -7),
         lead9pl = bin(-999, -9))]

LAGS   <- c("lag0", "lag1_2", "lag3_4", "lag5_6", "lag7_8", "lag9_10",
            "lag11_12", "lag13_14", "lag15_16", "lag17_18", "lag19pl")
LEADS  <- c("lead9pl", "lead7_8", "lead5_6", "lead3_4")
EV     <- c(LEADS, LAGS)
ROWLAB <- c("Year of change", "1-2 yrs", "3-4 yrs", "5-6 yrs", "7-8 yrs",
            "9-10 yrs", "11-12 yrs", "13-14 yrs", "15-16 yrs", "17-18 yrs",
            ">=19 yrs")

# W is the suicide control set. WH adds the criminal-justice controls the paper
# uses for homicide only. Worth being precise about the difference: W has no
# abortion variable in it, so the abortion rate cannot explain anything about
# Table 2. It is only ever a candidate explanation for Table 5 column (2),
# where the file gives us a plain abortionrate but the paper uses
# Donohue-Levitt's effective abortion rate, which is built differently.
W  <- c("afdcmax", "lnpersinc", "stateur", "femep", "sa14t19", "sa20t29",
        "sa30t39", "sa40t49", "sa50t59", "sa60t69", "sa70t79", "sa80t89",
        "sa90pl", "shwhite", "shblack")
WH <- c(W, "deathpenalty", "abortionrate", "prison_lag")

fm <- function(x, fe = "st + year")
  as.formula(paste("y ~", paste(x, collapse = "+"), "|", fe))

# 20-year weighted average of the lag coefficients, the row the paper reports
# at the bottom of Table 2. Returns estimate, se and p so the caller can star it.
wt    <- setNames(c(1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1) / 20, LAGS)
avg20 <- function(m) {
  b <- coef(m)[LAGS]; V <- vcov(m)[LAGS, LAGS]
  est <- 100 * sum(wt * b)
  s   <- 100 * sqrt(as.numeric(t(wt) %*% V %*% wt))
  c(est, s, 2 * pnorm(-abs(est / s)))
}


# ---- Sanity check: is our dependent variable the same as the authors'? -----
# The replication file ships suiciderate_elast_jag, already scaled. If we built
# ours correctly the two have to give the same coefficients. They agree to
# about 1e-04, so any gap against the paper is not coming from this step.
# Useful line for Worksheet A.3.

F0 <- D[sex_lab == "Female"]
F0[, y_auth := suiciderate_elast_jag]
chk_ours <- feols(fm(LAGS), F0, vcov = "hetero")
chk_auth <- feols(as.formula(paste("y_auth ~", paste(LAGS, collapse = "+"),
                                   "| st + year")), F0, vcov = "hetero")
print(data.frame(Check = "ours vs suiciderate_elast_jag",
                 Max_abs_coef_diff = sprintf("%.2e",
                   max(abs(coef(chk_ours)[LAGS] - coef(chk_auth)[LAGS])))),
      row.names = FALSE)


# ---- Table 1: year unilateral divorce was introduced, by state -------------
# Should come out as 9 pre-1964 states, 37 adopting between 1969 and 1985, and
# 5 never. Matches the paper state for state.

ST <- unique(D[, .(st, divyear)])[order(divyear, st)]
ST[, Group := fifelse(divyear < 1964, "pre-1964",
               fifelse(divyear > 1996, "never", as.character(divyear)))]
T1 <- ST[, .(N = .N, States = paste(st, collapse = ", ")),
         by = .(Group, divyear)][order(divyear)]
T1[, divyear := NULL]
print(T1)


# ---- Table 2: effect on suicide rates, four specifications by sex ----------
# (1) state + year FE only, (2) adds controls, (3) weights by population,
# (4) adds state-specific linear trends.
# Column (2) is the authors' preferred specification (paper p. 9), so that is
# the one the report should lead on, not column (1).
# Paper, female col (1): 1.6 -1.5 -1.5 -3.0 -8.0 -10.0 -11.9 -12.8 -13.3
#                        -16.4 -18.7, average -9.7 (2.3)
# Paper, male col (1): average -1.5 (1.3)

spec <- function(dd, s) switch(s,
  base     = feols(fm(LAGS), dd, vcov = "hetero"),
  controls = feols(fm(c(LAGS, W)), dd, vcov = "hetero"),
  wls      = feols(fm(c(LAGS, W)), dd, vcov = "hetero", weights = ~stpopgender),
  trends   = feols(fm(c(LAGS, W), "st + year + st[year]"), dd, vcov = "hetero"))

M2 <- list()
for (sx in c("Female", "Male")) {
  M <- lapply(c("base", "controls", "wls", "trends"),
              function(s) spec(D[sex_lab == sx], s))
  M2[[sx]] <- M
  tb <- data.frame(Row = c(ROWLAB, "AVERAGE EFFECT (20 yrs)", "Joint F-test (p)"))
  for (j in 1:4) {
    a <- avg20(M[[j]])
    tb[[paste0("(", j, ")")]] <- c(
      fmt(coef(M[[j]])[LAGS], se(M[[j]])[LAGS], pvalue(M[[j]])[LAGS]),
      sprintf("%.1f%s (%.1f)", a[1], star(a[3]), a[2]),
      sprintf("%.2f", wald(M[[j]], keep = "^lag", print = FALSE)$p))
  }
  names(tb)[1] <- paste(sx, "suicides")
  print(tb, row.names = FALSE)
}
# Table note for the report: *** p<0.01, ** p<0.05, * p<0.1, robust SEs in
# parentheses.


# ---- Table 5: intimate homicide, three definitions by sex ------------------
# Sample is 1968-1994 and drops Illinois (Chicago stopped reporting) and DC.
# Columns: (1) no controls, (2) with controls, (3) non-intimate placebo with
# controls, (4) triple difference.
#
# Careful with the placebo: it has to be built from fbimurd, the FBI total,
# not from murder, which is the NCHS count. spouse/family/known are all FBI
# numbers and mixing the two sources quietly breaks column (3). We had this
# wrong in an earlier version.
#
# The DDD is estimated by stacking the intimate and non-intimate rates with a
# full set of group interactions, so it comes with a standard error instead of
# being a bare difference of two coefficients. The point estimate is identical
# either way, which is the check that the stacking is set up right.
# Paper col (1): women -10.5 / -8.9 / -8.7, men +12.3 / +1.9 / -2.0
# Paper col (4): women -7.2 / -5.6 / -7.9

H <- D[year %between% c(1968, 1994) & !st %in% c("IL", "DC")]
stopifnot(H[sex == 2, .N] == 1323L)   # paper reports n = 1323

T5 <- data.frame()
for (s in c(2, 1)) for (v in c("spouse", "family", "known")) {
  A <- H[sex == s]
  A[, r := 1e6 * get(v) / stpopgender]
  A[, y := r / mean(r, na.rm = TRUE)]
  B <- H[sex == s]
  B[, r := 1e6 * (fbimurd - get(v)) / stpopgender]
  B[, y := r / mean(r, na.rm = TRUE)]

  m1 <- feols(fm("uni"), A, vcov = "hetero")
  m2 <- feols(fm(c("uni", WH)), A, vcov = "hetero")
  m3 <- feols(fm(c("uni", WH)), B, vcov = "hetero")

  A[, intim := 1L]; B[, intim := 0L]
  ms <- feols(as.formula(paste("y ~ (uni +", paste(WH, collapse = "+"),
              ")*intim | st^intim + year^intim")), rbind(A, B), cluster = ~st)

  T5 <- rbind(T5, data.frame(
    Sex = ifelse(s == 2, "Women", "Men"), Def = v,
    No_controls = fmt(coef(m1)[1], se(m1)[1], pvalue(m1)[1]),
    Controls    = fmt(coef(m2)[1], se(m2)[1], pvalue(m2)[1]),
    Placebo     = fmt(coef(m3)[1], se(m3)[1], pvalue(m3)[1]),
    DDD         = fmt(coef(ms)["uni:intim"], se(ms)["uni:intim"],
                      pvalue(ms)["uni:intim"])))
}
print(T5, row.names = FALSE)
# Note for the write-up: with the standard errors attached, none of the six
# triple differences is significant. The homicide section should not be
# written more confidently than that.


# ---- Placebo: other FBI index crimes ---------------------------------------
# Unilateral divorce should not move these. Paper: -0.0 / -2.1 / -2.2 / -0.3 /
# -1.5 / -7.9.

PL <- data.frame()
for (v in c("raperate", "robberyrate", "assaultrate", "burglaryrate",
            "larcenyrate", "autotheftrate")) {
  H[, y := get(v) / mean(get(v), na.rm = TRUE)]
  m <- feols(fm("uni"), H[sex == 2], vcov = "hetero")
  PL <- rbind(PL, data.frame(Crime = v,
              Effect = fmt(coef(m)[1], se(m)[1], pvalue(m)[1])))
}
print(PL, row.names = FALSE)


# ---- Plot helpers: event study estimates and a shared theme ----------------
# Normalisation matters for how we describe Figure 1. We centre the series so
# that the mean of the pre-change coefficients is zero, which is what the paper
# does ("normalized so that the pre-change effects are centered on zero"). It
# is not "relative to the two years before reform", so don't write that in the
# caption. The side effect is that the pre-period level is flat by
# construction and only the slope of the leads carries information, which is
# why the joint test further down is reported separately.

xpos <- setNames(c(-10, -7.5, -5.5, -3.5, 0, 1.5, 3.5, 5.5, 7.5, 9.5,
                   11.5, 13.5, 15.5, 17.5, 20), EV)

evstudy <- function(dd, extra = W) {
  m  <- feols(fm(c(EV, extra)), dd, vcov = "hetero")
  ct <- coeftable(m)[EV, ]
  o  <- rbind(data.table(k = xpos[EV], b = 100 * ct[, 1], se = 100 * ct[, 2]),
              data.table(k = -1.5, b = 0, se = 0))
  o[, b := b - mean(o[k < 0]$b)]
  o[order(k)]
}

gg <- function(dd, col = "#1B4F72") ggplot(dd, aes(k, b)) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = .3) +
  geom_vline(xintercept = 0, linetype = "22", colour = "grey55", linewidth = .3) +
  geom_ribbon(aes(ymin = b - se, ymax = b + se), alpha = .18, fill = col,
              colour = NA) +
  geom_line(linewidth = .7, colour = col) +
  geom_point(size = 1.2, colour = col) +
  scale_y_continuous(labels = function(x) paste0(x, "%")) +
  theme_minimal(11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        strip.text = element_text(face = "bold"))


# ---- Figure 1 of the report: suicide event study, by sex -------------------

ES <- rbindlist(lapply(c("Female", "Male"),
                       function(s) cbind(sex = s, evstudy(D[sex_lab == s]))))
ggsave("figures/fig1_suicide.pdf",
       gg(ES) + facet_wrap(~sex) +
         scale_x_continuous(breaks = seq(-10, 20, 5)) +
         labs(x = "Years since (until) unilateral divorce",
              y = "% change in suicide rate") +
         coord_cartesian(ylim = c(-22, 10)),
       width = 6.6, height = 3.1)


# ---- Pre-trend test: are the leads jointly zero? ---------------------------
# We claimed this in the draft without ever testing it. This is the test. It
# does back the claim, but now we can cite a number for it.

LT <- data.frame()
for (sx in c("Female", "Male")) {
  m  <- feols(fm(c(EV, W)), D[sex_lab == sx], vcov = "hetero")
  mc <- feols(fm(c(EV, W)), D[sex_lab == sx], cluster = ~st)
  wr <- wald(m,  keep = "^lead", print = FALSE)
  wc <- wald(mc, keep = "^lead", print = FALSE)
  LT <- rbind(LT, data.frame(Sex = sx,
              Robust    = sprintf("F = %.2f, p = %.3f", wr$stat, wr$p),
              Clustered = sprintf("F = %.2f, p = %.3f", wc$stat, wc$p)))
}
print(LT, row.names = FALSE)


# ---- Figure 2 of the report: female suicide by age group -------------------
# Each age coefficient is divided by the total population rather than by the
# group's own population, which is what makes the eleven panels add up to the
# aggregate effect.
#
# The sXX variables cover ages up to XX-1. We checked this rather than assuming
# it: the group populations sum to 98.6% of stpopgender, the suicide counts to
# essentially 100%, and the implied 1980 shares line up with the known US age
# distribution. The share table prints below so it is on the record.

AGES <- c("10", "15", "20", "25", "35", "45", "55", "65", "75", "85", "99")
ALAB <- c("Under 10", "10-14", "15-19", "20-24", "25-34", "35-44", "45-54",
          "55-64", "65-74", "75-84", "85+")
F2   <- D[sex == 2]
mbar <- mean(F2$rate)

z <- F2[year == 1980]
print(data.frame(Group = ALAB,
                 Pop_share_1980 = round(sapply(paste0("p", AGES),
                   function(v) sum(z[[v]])) / sum(z$stpopgender), 4)),
      row.names = FALSE)
cat(sprintf("age groups cover %.1f%% of the female population and %.1f%% of female suicides\n",
    100 * sum(sapply(paste0("p", AGES), function(v) sum(z[[v]]))) / sum(z$stpopgender),
    100 * sum(sapply(paste0("s", AGES), function(v) sum(z[[v]]))) / sum(z$suicide)))

AGE_ES <- rbindlist(lapply(seq_along(AGES), function(i) {
  dd <- copy(F2)
  dd[, y := (1e6 * get(paste0("s", AGES[i])) / stpopgender) / mbar]
  cbind(age = ALAB[i], evstudy(dd))
}))
AGE_ES <- rbind(AGE_ES, cbind(age = "All women", evstudy(copy(F2))))
AGE_ES[, age := factor(age, levels = c(ALAB, "All women"))]

# Sized generously on purpose. Eleven panels at the old 9.5 x 6.5 inches were
# unreadable once scaled into the document.
ggsave("figures/fig2_suicide_by_age.pdf",
       gg(AGE_ES) + facet_wrap(~age, ncol = 4, scales = "free_y") +
         scale_x_continuous(breaks = seq(-10, 20, 10)) +
         labs(x = "Years since (until) unilateral divorce",
              y = "Contribution to the % change in the aggregate rate",
              title = "Female suicide by age group"),
       width = 11, height = 7.5)


# ---- Additivity check for the age panels -----------------------------------
# Same specification as the figure itself, i.e. the event study with controls
# averaged over 20 years. The earlier version of this check used a static dummy
# with no controls, which is a different model, so the numbers in the draft
# need replacing. The residual gap is suicides with no age recorded.

AG <- data.frame()
for (i in seq_along(AGES)) {
  dd <- copy(F2)
  dd[, y := (1e6 * get(paste0("s", AGES[i])) / stpopgender) / mbar]
  AG <- rbind(AG, data.frame(Age = ALAB[i],
              Contribution_pp = round(avg20(feols(fm(c(EV, W)), dd,
                                                  vcov = "hetero"))[1], 2)))
}
AG <- rbind(AG,
  data.frame(Age = "SUM OF PANELS",
             Contribution_pp = round(sum(AG$Contribution_pp), 2)),
  data.frame(Age = "AGGREGATE REGRESSION",
             Contribution_pp = round(avg20(feols(fm(c(EV, W)), copy(F2),
                                                 vcov = "hetero"))[1], 2)))
print(AG, row.names = FALSE)


# ---- Figure 3 of the report: women murdered by intimates -------------------

HOM_ES <- rbindlist(lapply(c("spouse", "family", "known"), function(v) {
  dd <- copy(H[sex == 2])
  dd[, r := 1e6 * get(v) / stpopgender]
  dd[, y := r / mean(r, na.rm = TRUE)]
  cbind(def = c(spouse = "By spouse", family = "By family",
                known  = "By non-stranger")[v], evstudy(dd, extra = WH))
}))
HOM_ES[, def := factor(def, levels = c("By spouse", "By family",
                                       "By non-stranger"))]
ggsave("figures/fig3_homicide.pdf",
       gg(HOM_ES, "#7B241C") + facet_wrap(~def) +
         scale_x_continuous(breaks = seq(-10, 20, 10)) +
         labs(x = "Years since (until) unilateral divorce",
              y = "% change in homicide rate",
              title = "Women murdered by intimates"),
       width = 8.5, height = 3.2)


# ---- Omitted variable bias: putting a number on it -------------------------
# The class formula is beta_short = beta_long + gamma * delta, where delta is
# from regressing the omitted variable on the treatment with the same fixed
# effects and gamma is its coefficient in the long regression. femep, the
# female-to-male employment ratio, is the proxy we have for the female
# autonomy story. The identity is exact by FWL, so the last row of the table
# is also a check that we set the decomposition up correctly.
#
# Read the result carefully before writing it up. Both pieces are
# insignificant and the implied bias comes out small and positive, which is
# the opposite sign to the argument in the draft (that rising autonomy makes
# the estimate too negative). We should either drop that sign claim or say
# openly that our proxy does not support it. And whatever we say, observed
# controls only ever bound observed confounders.

FEM <- D[sex_lab == "Female"]
FEM[, id := as.integer(factor(st))]

m_short <- feols(y ~ uni         | st + year, FEM, cluster = ~st)
m_long  <- feols(y ~ uni + femep | st + year, FEM, cluster = ~st)
m_aux   <- feols(femep ~ uni     | st + year, FEM, cluster = ~st)
gam <- coef(m_long)["femep"]
del <- coef(m_aux)["uni"]

print(data.frame(
  Quantity = c("gamma (y on femep, given uni)", "delta (femep on uni)",
               "gamma * delta (implied bias)", "beta_short (without femep)",
               "beta_long (with femep)", "check: long + gamma*delta"),
  Value = c(sprintf("%+.4f (p %.3f)", gam, pvalue(m_long)["femep"]),
            sprintf("%+.4f (p %.3f)", del, pvalue(m_aux)["uni"]),
            sprintf("%+.2f pp", 100 * gam * del),
            sprintf("%+.2f pp", 100 * coef(m_short)[1]),
            sprintf("%+.2f pp", 100 * coef(m_long)[1]),
            sprintf("%+.2f pp", 100 * (coef(m_long)[1] + gam * del)))),
  row.names = FALSE)


# ---- Extension 1: inference, clustering and wild bootstrap -----------------
# This is the weakest link in the paper. An absorbing dummy plus a persistent
# outcome over 33 years is exactly the Bertrand-Duflo-Mullainathan setup, so
# the robust SEs the paper reports will overstate precision. Clustering is the
# first fix; the wild cluster bootstrap is a cheap second opinion on whether
# 51 clusters is enough.

m_rob  <- feols(y ~ uni | st + year, FEM, vcov = "hetero")
m_cl   <- feols(y ~ uni | st + year, FEM, cluster = ~st)
m_drop <- feols(y ~ uni | st + year, FEM[always == 0], cluster = ~st)

wild_p <- function(dd, B = 999) {
  t_obs <- coef(m_cl)[1] / se(m_cl)[1]
  m0 <- feols(y ~ 1 | st + year, dd, cluster = ~st)   # null imposed
  yh <- predict(m0); uh <- resid(m0)
  g  <- dd$st; ug <- unique(g)
  ts <- replicate(B, {
    w  <- sample(c(-1, 1), length(ug), TRUE)[match(g, ug)]
    d2 <- copy(dd)[, y := yh + uh * w]
    mb <- feols(y ~ uni | st + year, d2, cluster = ~st)
    coef(mb)[1] / se(mb)[1]
  })
  mean(abs(ts) >= abs(t_obs))
}
p_wild <- wild_p(FEM)


# ---- Extension 2: the alternative law coding in lfdivlaw -------------------
# lfdivlaw is missing for 1991-96 in every state, so it has to be read at the
# state level, not row by row.
#
# Open question for the report, needs the codebook before we cite it. What
# this variable actually does is set 15 states that divyear treats as adopters
# to 2000, i.e. it moves them into the never-treated group (printed below).
# So calling this row "Friedberg coding" in the draft is wrong twice over:
# divyear already follows Friedberg (1998), and this is not simply a stricter
# version of it. If those 15 states did have some form of unilateral divorce,
# they are contaminated controls here and the -2.3 is biased toward zero
# rather than being a clean robustness check. Rename the row once we know.

FEM[, lf     := as.integer(na.omit(lfdivlaw)[1]), by = st]
FEM[, uni_lf := as.integer(lf <= 1996 & year >= lf)]
m_lf <- feols(y ~ uni_lf | st + year, FEM, cluster = ~st)

LFCHK <- unique(FEM[, .(st, divyear, lf)])[divyear != lf][order(st)]
setnames(LFCHK, "lf", "lfdivlaw_state")
print(LFCHK, row.names = FALSE)


# ---- Extension 3: Goodman-Bacon decomposition ------------------------------
# A 2x2 is clean when its control group is not yet treated during the window.
# That makes "treated vs untreated" clean, and also "earlier vs later treated",
# because the later group has not been treated yet in that comparison. The
# contaminated ones are "later vs earlier treated" and "later vs always
# treated", which both use already-treated states as controls.
#
# We had this backwards in the draft and it changes the headline. The clean
# share is 33.5%, not 22.9%. And the biggest contaminated block, "later vs
# always treated" at 41% of the weight, is the most negative of the four at
# -0.127, so "contamination drags the estimate toward zero" is not what is
# happening. The finding to lead with is the next section: drop the
# always-treated states and the static estimate collapses from -5.6 to -0.6.

library(bacondecomp); library(did)

BAC <- as.data.table(bacon(y ~ uni,
         as.data.frame(FEM[, .(id, year, y, uni)]),
         id_var = "id", time_var = "year"))
BAC[, clean := type %in% c("Treated vs Untreated", "Earlier vs Later Treated")]
print(BAC[, .(weight = round(sum(weight), 4),
              est    = round(sum(weight * estimate) / sum(weight), 4)),
          by = .(type, clean)][order(-weight)], row.names = FALSE)
cat(sprintf("clean %.1f%% (est %.4f) | contaminated %.1f%% (est %.4f)\n",
    100 * BAC[clean == TRUE,  sum(weight)],
    BAC[clean == TRUE,  sum(weight * estimate) / sum(weight)],
    100 * BAC[clean == FALSE, sum(weight)],
    BAC[clean == FALSE, sum(weight * estimate) / sum(weight)]))

# The decomposition is self-checking: weights sum to one and their weighted
# average has to reproduce the TWFE coefficient exactly. If this line ever
# stops matching, something upstream has changed.
cat(sprintf("Bacon check: weights %.4f | weighted avg %.5f | TWFE %.5f\n",
    sum(BAC$weight), sum(BAC$weight * BAC$estimate), coef(m_rob)[1]))


# ---- Extension 4: Callaway-Sant'Anna ---------------------------------------
# The always-treated states have no pre-period so they have to be dropped,
# which is why this is not on the same sample as the TWFE column. Compare it
# with the -0.6 (same 42 states), not with the -5.6 on all 51.
# Only 5 never-treated states are left as controls, so the SEs widen a lot.

cs_d <- as.data.frame(FEM[always == 0,
          .(id, year, y, g = ifelse(never == 1L, 0L, divyear))])

fit_cs <- function(ctl) suppressWarnings(att_gt(
  yname = "y", tname = "year", idname = "id", gname = "g", data = cs_d,
  control_group = ctl, est_method = "reg", bstrap = TRUE, cband = FALSE,
  base_period = "universal"))

ag_n <- fit_cs("nevertreated")
ag_y <- fit_cs("notyettreated")
cs_n <- aggte(ag_n, type = "simple", na.rm = TRUE)
cs_y <- aggte(ag_y, type = "simple", na.rm = TRUE)
dyn  <- suppressWarnings(aggte(ag_n, type = "dynamic", na.rm = TRUE))

# On the pre-trend test: the did package does offer a joint pre-test, but on
# this sample it cannot compute one, because 5 never-treated states leave the
# covariance matrix singular. So the draft's wording was right by accident.
# Say it precisely: the test is not computable here, and report the
# pre-period ATTs instead.
cat(sprintf("CS pre-test: %s\n",
    if (is.null(ag_n$W) || is.na(ag_n$W))
      "not computable (singular covariance matrix, only 5 never-treated states)"
    else sprintf("W = %.3f (p %.4f)", ag_n$W, ag_n$Wpval)))

DY <- data.table(e = dyn$egt, att = dyn$att.egt, se = dyn$se.egt)
cat(sprintf("CS pre-period ATTs: n = %d, mean %+.4f, max |t| = %.2f\n",
    DY[e < -1, .N], DY[e < -1, mean(att)],
    DY[e < -1, max(abs(att / se), na.rm = TRUE)]))


# ---- Figure 4 of the report: Callaway-Sant'Anna dynamic effects ------------
# This is the figure that explains the gap between -0.6 and -19.4. The effect
# builds steadily with time since reform, and the "simple" aggregation puts a
# lot of weight on the long horizons of the early (1969-73) cohorts where it is
# largest. Put it next to Figure 1 and compare like with like.

ggsave("figures/fig4_cs_dynamic.pdf",
       gg(DY[e %between% c(-10, 20), .(k = e, b = 100 * att, se = 100 * se)],
          "#1E8449") +
         scale_x_continuous(breaks = seq(-10, 20, 5)) +
         labs(x = "Years since unilateral divorce",
              y = "% change in female suicide rate",
              title = "Callaway-Sant'Anna dynamic effects (never-treated controls)"),
       width = 6.6, height = 3.1)

print(data.frame(
  Horizon = c("0-5 yrs", "6-10 yrs", "11-15 yrs", "16+ yrs", "all post"),
  CS_ATT  = sprintf("%+.1f pp", 100 * c(
    DY[e %between% c(0, 5),   mean(att)], DY[e %between% c(6, 10),  mean(att)],
    DY[e %between% c(11, 15), mean(att)], DY[e >= 16, mean(att)],
    DY[e >= 0, mean(att)]))), row.names = FALSE)


# ---- Extension summary table -----------------------------------------------
# N, states and clusters are in here on purpose: the samples differ across rows
# and the report has to say so rather than comparing the numbers as if they
# were like for like.

EXT <- data.frame(
  Specification = c("TWFE, robust SE (as in paper)", "TWFE, clustered by state",
                    "TWFE, wild cluster bootstrap", "TWFE, dropping always-treated",
                    "TWFE, lfdivlaw coding", "Callaway-Sant'Anna, never-treated",
                    "Callaway-Sant'Anna, not-yet-treated"),
  Effect = c(fmt(coef(m_rob)[1],  se(m_rob)[1],  pvalue(m_rob)[1]),
             fmt(coef(m_cl)[1],   se(m_cl)[1],   pvalue(m_cl)[1]),
             sprintf("%.1f (p = %.3f)", 100 * coef(m_cl)[1], p_wild),
             fmt(coef(m_drop)[1], se(m_drop)[1], pvalue(m_drop)[1]),
             fmt(coef(m_lf)[1],   se(m_lf)[1],   pvalue(m_lf)[1]),
             fmt(cs_n$overall.att, cs_n$overall.se,
                 2 * pnorm(-abs(cs_n$overall.att / cs_n$overall.se))),
             fmt(cs_y$overall.att, cs_y$overall.se,
                 2 * pnorm(-abs(cs_y$overall.att / cs_y$overall.se)))),
  N        = c(rep(nrow(FEM), 3), nrow(FEM[always == 0]), nrow(FEM),
               rep(nrow(cs_d), 2)),
  States   = c(rep(uniqueN(FEM$st), 3), uniqueN(FEM[always == 0]$st),
               uniqueN(FEM$st), rep(uniqueN(cs_d$id), 2)),
  Clusters = c(1, rep(uniqueN(FEM$st), 2), uniqueN(FEM[always == 0]$st),
               uniqueN(FEM$st), rep(uniqueN(cs_d$id), 2)))
print(EXT, row.names = FALSE)


# ---- Comparison with the published Table 2 ---------------------------------
# Column by column, not one blanket claim. The "within 1.6 pp" line in the
# draft is true of column (1) and only column (1), so the per-column averages
# print underneath and we should quote whichever one we are talking about.

CMP <- data.frame(Row = ROWLAB,
                  Ours  = round(100 * coef(M2$Female[[1]])[LAGS], 1),
                  Paper = c(1.6, -1.5, -1.5, -3.0, -8.0, -10.0, -11.9, -12.8,
                            -13.3, -16.4, -18.7))
CMP$Diff <- round(CMP$Ours - CMP$Paper, 1)
CMP <- rbind(CMP, data.frame(Row = "MAX ABS DEVIATION", Ours = NA, Paper = NA,
                             Diff = max(abs(CMP$Diff))))
print(CMP, row.names = FALSE)

COLAVG <- data.frame(Column = c("(1) FE only", "(2) + controls", "(3) WLS",
                                "(4) + trends"))
for (sx in c("Female", "Male"))
  COLAVG[[sx]] <- sapply(1:4, function(j) {
    a <- avg20(M2[[sx]][[j]])
    sprintf("%.1f%s (%.1f)", a[1], star(a[3]), a[2])
  })
print(COLAVG, row.names = FALSE)


# ---- Session info ----------------------------------------------------------
# Printed so the exact R and package versions are part of what we hand in.

sessionInfo()
