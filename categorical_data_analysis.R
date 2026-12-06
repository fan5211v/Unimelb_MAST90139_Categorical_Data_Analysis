# ======================================================================
# Categorical Data Analysis: Choosing a Model from the Structure of the Response

# ======================================================================

# ======================================================================
# Task 0: Import Libraries
# ======================================================================

library(MASS)
library(nnet)
library(geepack)

LABELS_STATUS = c("normal", "mild", "severe")
COLS_SEX      = c(male = "steelblue", female = "firebrick")
COLS_STATUS   = c("steelblue", "orange", "firebrick")  # Normal, mild, severe
COLS_SMOKE    = c("steelblue", "firebrick")            # Non-smoker, smoker

# ======================================================================
# Task 1: Data Loading
# ======================================================================

load_data = function(name) {
  return(read.csv(file.path("data", paste0(name, ".csv")), stringsAsFactors = TRUE))
}

df_btl = load_data("beetles")
df_att = load_data("attitudes")
df_dp  = load_data("death_penalty")
df_pn  = load_data("pneumoconiosis")
df_whz = load_data("wheeze")

df_att$sex      = relevel(df_att$sex, ref = "male")
df_dp$defendant = relevel(df_dp$defendant, ref = "black")
df_dp$victim    = relevel(df_dp$victim, ref = "black")

print(df_btl)
print(head(df_att))
print(df_dp)
print(df_pn)
print(head(df_whz, 8))
writeLines("")
print(paste("Beetles:", sum(df_btl$n)))
print(paste("Survey respondents:", sum(df_att$agree + df_att$disagree)))
print(paste("Homicide defendants:", sum(df_dp$yes + df_dp$no)))
print(paste("Coal miners:", sum(df_pn[, LABELS_STATUS])))
print(paste("Children:", length(unique(df_whz$id))))

# ---- Functions ---------------------------------------------------------

# 95% Wald confidence interval of a linear combination L of the coefficients, on the exponential scale
calc_or = function(coefs, covs, L) {
  est = sum(L * coefs)
  se  = sqrt(as.numeric(t(L) %*% covs %*% L))
  return(c(OR = exp(est), Lower = exp(est - qnorm(0.975) * se), Upper = exp(est + qnorm(0.975) * se)))
}

calc_lrt = function(model_small, model_big) {
  stat = deviance(model_small) - deviance(model_big)
  dof  = df.residual(model_small) - df.residual(model_big)
  return(data.frame(Deviance = round(stat, 3), df = dof, p_value = signif(pchisq(stat, dof, lower.tail = FALSE), 3)))
}

# Goodness of fit against the saturated model
calc_gof = function(model) {
  pearson = sum(residuals(model, type = "pearson")^2)
  dof = df.residual(model)
  return(data.frame(Deviance = round(deviance(model), 3), Pearson = round(pearson, 3), df = dof,
                    p_Deviance = signif(pchisq(deviance(model), dof, lower.tail = FALSE), 3),
                    p_Pearson  = signif(pchisq(pearson, dof, lower.tail = FALSE), 3)))
}

# ======================================================================
# Task 2: Grouped Binary Response (Beetle Mortality)
# ======================================================================

# Groups of beetles were sprayed with an insecticide at 8 dosages, where the dosage is $\log_{10}$ of the dose.

# ---- Task 2.1: Empirical Logits ----------------------------------------

logits = with(df_btl, log((killed + 0.5) / (n - killed + 0.5)))

plot(df_btl$dosage, logits, pch = 16, xlab = "Dosage", ylab = "Empirical Logit", main = "Empirical Logits against Dosage")
abline(lm(logits ~ df_btl$dosage), lty = 2)

# The empirical logits rise with the dosage and are roughly linear, with some curvature that is checked below.

# ---- Task 2.2: Logistic Regression -------------------------------------

model_btl = glm(cbind(killed, n - killed) ~ dosage, family = binomial, data = df_btl)

print(summary(model_btl)$coefficients)
writeLines("")
print("95% confidence interval of the slope:")
print(round(coef(model_btl)[2] + c(-1, 1) * qnorm(0.975) * sqrt(vcov(model_btl)[2, 2]), 2))

# ---- Task 2.3: Quantities of Interest ----------------------------------

# The dosage that kills half of the beetles is $LD_{50} = -\beta_0 / \beta_1$. Its standard error is computed with the delta method.

beta = coef(model_btl)
ld50 = as.numeric(-beta[1] / beta[2])
grad = as.numeric(c(-1 / beta[2], beta[1] / beta[2]^2))
se_ld50 = sqrt(as.numeric(t(grad) %*% vcov(model_btl) %*% grad))

or_dose = calc_or(beta, vcov(model_btl), c(0, 0.1))

pred = predict(model_btl, data.frame(dosage = 1.8), se.fit = TRUE)
prob_18 = plogis(pred$fit + c(0, -1, 1) * qnorm(0.975) * pred$se.fit)

print(paste("LD50:", round(ld50, 4)))
print(paste("95% confidence interval of LD50:", round(ld50 - qnorm(0.975) * se_ld50, 4), "to", round(ld50 + qnorm(0.975) * se_ld50, 4)))
writeLines("")
print("Odds ratio of death for an increase of 0.1 in dosage:")
print(round(or_dose, 2))
writeLines("")
print("Probability of death at a dosage of 1.8 (estimate, lower, upper):")
print(round(as.numeric(prob_18), 3))

# ---- Task 2.4: Goodness of Fit -----------------------------------------

res_dev = residuals(model_btl, type = "deviance")

print(calc_gof(model_btl), row.names = FALSE)
writeLines("")
print(round(res_dev, 2))

# ---- Task 2.5: Quadratic Term and Other Link Functions -----------------

model_btl_quad = glm(cbind(killed, n - killed) ~ dosage + I(dosage^2), family = binomial, data = df_btl)

links = c("logit", "probit", "cloglog")
models_link = lapply(setNames(links, links), function(l) glm(cbind(killed, n - killed) ~ dosage, family = binomial(link = l), data = df_btl))

df_link = do.call(rbind, lapply(models_link, calc_gof))
df_link$AIC = round(sapply(models_link, AIC), 2)
# Dosage at which the fitted probability is 0.5
df_link$LD50 = round(sapply(models_link, function(m) as.numeric((m$family$linkfun(0.5) - coef(m)[1]) / coef(m)[2])), 4)

print("Quadratic against linear logistic model:")
print(calc_lrt(model_btl, model_btl_quad), row.names = FALSE)
writeLines("")
print("Linear models with different link functions:")
print(df_link)

grid = data.frame(dosage = seq(1.68, 1.89, length.out = 200))
cols = c("black", "orange", "firebrick")

par(mfrow = c(1, 2))
plot(df_btl$dosage, df_btl$killed / df_btl$n, pch = 16, xlab = "Dosage", ylab = "Proportion Killed", main = "Fitted Dose-Response Curves")
for (i in 1:3) {
  lines(grid$dosage, predict(models_link[[i]], grid, type = "response"), col = cols[i])
}
legend("topleft", legend = links, col = cols, lty = 1, bty = "n")
plot(df_btl$dosage, res_dev, pch = 16, ylim = c(-2, 2), xlab = "Dosage", ylab = "Deviance Residual", main = "Residuals of the Logit Model")
abline(h = 0, lty = 2)

# - The odds of death are multiplied by about 30 (16.9 to 52.6) for an increase of 0.1 in dosage, and half of the beetles are killed at a dosage of about 1.771.
# - The fit of the logit model is doubtful: the deviance test rejects it at the 5% level (p = 0.034), the Pearson test is just above it (p = 0.060), and the residuals show a pattern.
# - A quadratic term improves the logit model significantly (p = 0.0035).
# - The complementary log-log link fits well without an extra term (p = 0.47) and has the lowest AIC. It is the most suitable of the three links for these data, probably because the curve is not symmetric. LD50 changes only slightly, from 1.771 to 1.779.

# ======================================================================
# Task 3: Grouped Binary Response with an Ordered Predictor (Attitudes to the Role of Women)
# ======================================================================

# Respondents of two surveys in 1974 and 1975 were asked whether they agreed that "women should take care of running their homes and leave the running of the country up to men".

# ---- Task 3.1: Observed Proportions ------------------------------------

df_att$prop = with(df_att, agree / (agree + disagree))

print(round(xtabs(prop ~ education + sex, data = df_att), 3))

# The proportion agreeing falls steadily with education for both sexes.

# ---- Task 3.2: Education as a Nominal Factor ---------------------------

formula_att = cbind(agree, disagree) ~ factor(education) + sex
model_att_add = glm(formula_att, family = binomial, data = df_att)
model_att_sat = glm(cbind(agree, disagree) ~ factor(education) * sex, family = binomial, data = df_att)

print("Test of additivity on the logit scale:")
print(calc_lrt(model_att_add, model_att_sat), row.names = FALSE)

# Additivity of the nominal effects is not rejected (p = 0.175). This test spends 11 degrees of freedom, so it has little power against a particular form of interaction.

# ---- Task 3.3: Education as a Numerical Variable -----------------------

model_att_e    = glm(cbind(agree, disagree) ~ education,       family = binomial, data = df_att)
model_att_es   = glm(cbind(agree, disagree) ~ education + sex, family = binomial, data = df_att)
model_att_int  = glm(cbind(agree, disagree) ~ education * sex, family = binomial, data = df_att)
model_att_fac  = glm(cbind(agree, disagree) ~ factor(education), family = binomial, data = df_att)

models_att = list("Education" = model_att_e, "Education + sex" = model_att_es, "Education * sex" = model_att_int,
                  "factor(education)" = model_att_fac, "factor(education) + sex" = model_att_add,
                  "factor(education) * sex" = model_att_sat)

df_models_att = data.frame(
  Parameters = sapply(models_att, function(m) m$rank),
  Deviance   = round(sapply(models_att, deviance), 2),
  df         = sapply(models_att, df.residual),
  p_value    = signif(sapply(models_att, function(m) pchisq(deviance(m), df.residual(m), lower.tail = FALSE)), 3),
  AIC        = round(sapply(models_att, AIC), 1),
  BIC        = round(sapply(models_att, BIC), 1)
)
df_models_att$p_value[df_models_att$df == 0] = NA

print(df_models_att)
writeLines("")
print("Education * sex against education + sex:")
print(calc_lrt(model_att_es, model_att_int), row.names = FALSE)
writeLines("")
print("Linear against nominal education, both with sex interaction:")
print(calc_lrt(model_att_int, model_att_sat), row.names = FALSE)
writeLines("")
print(summary(model_att_int)$coefficients)

# Using the order of the years, a straight line in education describes the data well (p = 0.44 against the saturated model) with far fewer parameters. With one degree of freedom, the interaction with sex is now significant (p = 0.028).
# `education * sex` has the lowest AIC and is chosen here. BIC prefers the model with education alone, so the difference between the sexes is small compared with the effect of education.

# ---- Task 3.4: Odds Ratios ---------------------------------------------

beta = coef(model_att_int)
covs = vcov(model_att_int)

ors_att = rbind(
  "One more year of education, male"   = calc_or(beta, covs, c(0, 1, 0, 0)),
  "One more year of education, female" = calc_or(beta, covs, c(0, 1, 0, 1)),
  "Female vs male, 8 years"            = calc_or(beta, covs, c(0, 0, 1, 8)),
  "Female vs male, 12 years"           = calc_or(beta, covs, c(0, 0, 1, 12)),
  "Female vs male, 16 years"           = calc_or(beta, covs, c(0, 0, 1, 16))
)

# Years of education at which both fitted curves cross
cross = as.numeric(-beta["sexfemale"] / beta["education:sexfemale"])

print(round(ors_att, 3))
writeLines("")
print(paste("The fitted curves cross at", round(cross, 1), "years of education"))

plot(NULL, xlim = c(6, 17), ylim = c(0, 0.9), xlab = "Years of Education", ylab = "Proportion Agreeing", main = "Observed Proportions and Fitted Curves")
for (s in c("male", "female")) {
  d = df_att[df_att$sex == s, ]
  # The area of a point is proportional to the number of respondents
  points(d$education, d$prop, col = adjustcolor(COLS_SEX[s], alpha.f = 0.7), pch = 16, cex = sqrt(d$agree + d$disagree) / 9)
  e = seq(6, 17, length.out = 200)
  lines(e, predict(model_att_int, data.frame(education = e, sex = s), type = "response"), col = COLS_SEX[s], lwd = 2)
}
legend("topright", legend = c("Male", "Female"), col = COLS_SEX, pch = 16, lty = 1, bty = "n")

# - Each extra year of education multiplies the odds of agreeing by 0.77 for men and 0.71 for women.
# - The curves cross at about 11 years. At 16 years women have lower odds than men (odds ratio 0.66, 0.45 to 0.97). At 8 years their odds are higher (1.27), but the interval includes 1.

# ======================================================================
# Task 4: Contingency Table (Death Penalty in Florida)
# ======================================================================

# Defendants convicted of homicide in 20 Florida counties during 1976-1977 are classified by their race, the race of the victim and whether they received the death penalty (Radelet, 1981).

# ---- Task 4.1: Marginal and Conditional Proportions --------------------

calc_rate = function(df, by) {
  tab = aggregate(df[, c("yes", "no")], by = df[, by, drop = FALSE], FUN = sum)
  tab$total = tab$yes + tab$no
  tab$rate = round(tab$yes / tab$total, 3)
  return(tab)
}

print("By race of the defendant:")
print(calc_rate(df_dp, "defendant"), row.names = FALSE)
writeLines("")
print("By race of the victim:")
print(calc_rate(df_dp, "victim"), row.names = FALSE)
writeLines("")
print("By race of both:")
print(calc_rate(df_dp, c("defendant", "victim")), row.names = FALSE)
writeLines("")
print("Race of the victim by race of the defendant:")
print(xtabs(yes + no ~ defendant + victim, data = df_dp))

rate_marg = calc_rate(df_dp, "defendant")
rate_cond = calc_rate(df_dp, c("defendant", "victim"))
mat_cond  = xtabs(rate ~ defendant + victim, data = rate_cond)
mat_count = with(rate_cond, tapply(paste0(yes, "/", total), list(defendant, victim), identity))

par(mfrow = c(1, 2))
barplot(setNames(rate_marg$rate, rate_marg$defendant), ylim = c(0, 0.22), col = c("grey30", "grey80"),
        xlab = "Race of the Defendant", ylab = "Proportion Sentenced to Death", main = "All Cases")
pos = barplot(mat_cond, beside = TRUE, ylim = c(0, 0.22), col = c("grey30", "grey80"),
              xlab = "Race of the Victim", main = "Separated by the Race of the Victim")
text(pos, as.numeric(mat_cond) + 0.008, mat_count[cbind(rownames(mat_cond)[row(mat_cond)], colnames(mat_cond)[col(mat_cond)])], cex = 0.8)
legend("topleft", legend = c("Black defendant", "White defendant"), fill = c("grey30", "grey80"), bty = "n")

# **Simpson's paradox.** Over all cases, white defendants are sentenced to death a little more often than black defendants (11.9% against 10.2%). When the cases are separated by the race of the victim, the order is reversed for both groups of victims. This happens because death sentences are more common when the victim is white (14.0% against 5.4%), and most white defendants had a white victim (151 of 160).

# ---- Task 4.2: Log-Linear Models ---------------------------------------

# With D for the race of the defendant, V for the race of the victim and P for the penalty, the counts are modelled as Poisson.

df_long = data.frame(
  D = rep(df_dp$defendant, 2),
  V = rep(df_dp$victim, 2),
  P = factor(rep(c("yes", "no"), each = 4), levels = c("no", "yes")),
  count = c(df_dp$yes, df_dp$no)
)

formulas_ll = list(
  "i.   Mutual independence"          = count ~ D + V + P,
  "ii.  P independent of (D, V)"      = count ~ D * V + P,
  "iii. P independent of V, given D"  = count ~ D * V + D * P,
  "iv.  P independent of D, given V"  = count ~ D * V + V * P,
  "No three-way interaction"          = count ~ D * V + D * P + V * P
)

models_ll = lapply(formulas_ll, glm, family = poisson, data = df_long)
df_ll = do.call(rbind, lapply(models_ll, calc_gof))

print(df_ll)
writeLines("")
print("Smallest expected count of each model:")
print(round(sapply(models_ll, function(m) min(fitted(m))), 2))

# Mutual independence (i) is strongly rejected. Independence of the penalty from both races (ii) is rejected at the 5% level by the deviance test (p = 0.043), but not by the Pearson test (p = 0.073). Independence from the victim given the defendant (iii) is rejected. Independence from the defendant given the victim (iv) is not rejected.

# ---- Task 4.3: Logistic Regression -------------------------------------

# The race of both is fixed in a logistic regression, so mutual independence cannot be tested.

models_lr = list(
  "ii.  Intercept only" = glm(cbind(yes, no) ~ 1,                  family = binomial, data = df_dp),
  "iii. Defendant only" = glm(cbind(yes, no) ~ defendant,          family = binomial, data = df_dp),
  "iv.  Victim only"    = glm(cbind(yes, no) ~ victim,             family = binomial, data = df_dp),
  "Defendant + victim"  = glm(cbind(yes, no) ~ defendant + victim, family = binomial, data = df_dp)
)
df_lr = do.call(rbind, lapply(models_lr, calc_gof))

model_dp = models_lr[["Defendant + victim"]]
ors_dp = rbind(
  "White vs black defendant" = calc_or(coef(model_dp), vcov(model_dp), c(0, 1, 0)),
  "White vs black victim"    = calc_or(coef(model_dp), vcov(model_dp), c(0, 0, 1))
)

print(df_lr)
writeLines("")
print("Effect of the defendant, given the victim:")
print(calc_lrt(models_lr[["iv.  Victim only"]], model_dp), row.names = FALSE)
print("Effect of the victim, given the defendant:")
print(calc_lrt(models_lr[["iii. Defendant only"]], model_dp), row.names = FALSE)
writeLines("")
print(round(ors_dp, 3))

# ---- Task 4.4: Exact Test for the Small Table --------------------------

# One cell is zero and some expected counts are small, so the chi-squared approximation is checked with an exact conditional test of hypothesis iv.

tab_dp = xtabs(count ~ D + P + V, data = df_long)
test_exact = mantelhaen.test(tab_dp, exact = TRUE)

print(paste("Exact p-value:", signif(test_exact$p.value, 3)))
print(paste("Common odds ratio, white vs black defendant:", round(test_exact$estimate, 3)))
print(paste("95% confidence interval:", round(test_exact$conf.int[1], 3), "to", round(test_exact$conf.int[2], 3)))

# - The logistic regressions give the same deviances as the log-linear models for hypotheses ii to iv.
# - Given the defendant, the odds of a death sentence are 3.8 times as high when the victim is white (1.36 to 10.4).
# - Given the victim, the odds for a white defendant are 0.64 times those for a black defendant, but the interval (0.29 to 1.41) includes 1. The exact test agrees (p = 0.30).
# - Not rejecting hypothesis iv does not show that the race of the defendant has no effect. There are only 36 death sentences, one cell is zero and the interval is wide.
# - The data also contain no information on other features of the cases, such as their severity.

# ======================================================================
# Task 5: Response with Several Categories (Pneumoconiosis in Coal Miners)
# ======================================================================

# Coal miners are classified by the severity of pneumoconiosis and by the number of years they worked at the coal face.

# ---- Task 5.1: Data in Long Form ---------------------------------------

df_pnl = data.frame(
  year   = rep(df_pn$year, 3),
  status = factor(rep(LABELS_STATUS, each = nrow(df_pn)), levels = LABELS_STATUS),
  count  = unlist(df_pn[, LABELS_STATUS], use.names = FALSE)
)
props_pn = as.matrix(df_pn[, LABELS_STATUS]) / rowSums(df_pn[, LABELS_STATUS])

print(round(data.frame(year = df_pn$year, n = rowSums(df_pn[, LABELS_STATUS]), props_pn), 3), row.names = FALSE)

# ---- Task 5.2: Nominal Response (Multinomial Logit) --------------------

calc_multinom = function(formula) {
  return(multinom(formula, data = df_pnl, weights = count, Hess = TRUE, trace = FALSE, reltol = 1e-12, maxit = 1000))
}

model_nom = calc_multinom(status ~ year)
summ = summary(model_nom)

# Order of the covariance matrix: both coefficients of mild, then both of severe
or_mild   = calc_or(as.numeric(t(coef(model_nom))), vcov(model_nom), c(0, 10, 0, 0))
or_severe = calc_or(as.numeric(t(coef(model_nom))), vcov(model_nom), c(0, 0, 0, 10))

print("Coefficients:")
print(round(summ$coefficients, 4))
print("Standard errors:")
print(round(summ$standard.errors, 4))
writeLines("")
print("Odds ratios against normal for 10 more years:")
print(round(rbind(mild = or_mild, severe = or_severe), 2))
writeLines("")
print("Probabilities after 25 years:")
print(round(predict(model_nom, data.frame(year = 25), type = "probs"), 3))

# ---- Task 5.3: Ordinal Response (Proportional Odds) --------------------

# The model is $\text{logit}\, P(Y \le j) = \alpha_j - \beta x$, so a positive $\beta$ moves the miners towards more severe categories.

calc_polr = function(formula) {
  df_ord = df_pnl
  df_ord$status = ordered(df_ord$status, levels = LABELS_STATUS)
  return(polr(formula, data = df_ord[df_ord$count > 0, ], weights = count, Hess = TRUE, method = "logistic"))
}

model_ord = calc_polr(status ~ year)
or_ord = calc_or(coef(model_ord), vcov(model_ord)[1, 1, drop = FALSE], 10)

print(round(summary(model_ord)$coefficients, 4))
writeLines("")
print("Odds ratio of a more severe status for 10 more years:")
print(round(or_ord, 2))
writeLines("")
print("Probabilities after 25 years:")
print(round(predict(model_ord, data.frame(year = 25), type = "probs"), 3))

# ---- Task 5.4: Checking the Assumptions --------------------------------

# The proportional odds model assumes the same slope for both cut points. As a check, each cut point is fitted separately. The effect of years is also compared on the log scale.

cut_1 = glm(cbind(mild + severe, normal) ~ year, family = binomial, data = df_pn)
cut_2 = glm(cbind(severe, normal + mild) ~ year, family = binomial, data = df_pn)
df_cut = data.frame(Cut = c("Mild or severe", "Severe"),
                    Slope = c(coef(cut_1)[2], coef(cut_2)[2]),
                    SE = c(sqrt(vcov(cut_1)[2, 2]), sqrt(vcov(cut_2)[2, 2])))

models_pn = list(
  "Nominal, year"      = model_nom,
  "Ordinal, year"      = model_ord,
  "Nominal, log(year)" = calc_multinom(status ~ log(year)),
  "Ordinal, log(year)" = calc_polr(status ~ log(year))
)

calc_gof_pn = function(model) {
  n = rowSums(df_pn[, LABELS_STATUS])
  prob = predict(model, data.frame(year = df_pn$year), type = "probs")
  obs = as.matrix(df_pn[, LABELS_STATUS])
  expd = prob * n
  dev = 2 * sum(obs[obs > 0] * log(obs[obs > 0] / expd[obs > 0]))
  npar = if (inherits(model, "polr")) 3 else 4
  dof = nrow(obs) * 2 - npar
  return(data.frame(Parameters = npar, Deviance = round(dev, 2), df = dof, p_value = signif(pchisq(dev, dof, lower.tail = FALSE), 3),
                    AIC = round(AIC(model), 2)))
}

df_pn_models = do.call(rbind, lapply(models_pn, calc_gof_pn))

print(df_cut, row.names = FALSE, digits = 3)
writeLines("")
print(df_pn_models)
writeLines("")
print("Probabilities after 25 years:")
print(round(t(sapply(models_pn, predict, newdata = data.frame(year = 25), type = "probs")), 3))

grid = data.frame(year = seq(5.8, 51.5, length.out = 200))
par(mfrow = c(1, 3))
for (j in 1:3) {
  plot(df_pn$year, props_pn[, j], pch = 16, ylim = c(0, 1), xlab = "Years at the Coal Face", ylab = "Probability", main = LABELS_STATUS[j])
  lines(grid$year, predict(model_ord, grid, type = "probs")[, j], col = "black", lty = 2)
  lines(grid$year, predict(models_pn[["Ordinal, log(year)"]], grid, type = "probs")[, j], col = COLS_STATUS[j], lwd = 2)
  legend(ifelse(j == 1, "bottomleft", "topleft"), legend = c("Ordinal, year", "Ordinal, log(year)"), col = c("black", COLS_STATUS[j]), lty = c(2, 1), bty = "n")
}

# - Both models with `year` reproduce the picture that 10 more years at the coal face multiply the odds of a worse status by about 2.3 to 3.0.
# - The two separately fitted slopes of the ordinal cut points are very close (0.096 and 0.094), which supports the proportional odds assumption.
# - Using the order saves a parameter and lowers the AIC.
# - `log(year)` fits clearly better than `year` in both models. The proportional odds model with `log(year)` has the lowest AIC and is preferred. It raises the estimated probability of severe disease after 25 years from 0.078 to 0.098.

# ======================================================================
# Task 6: Repeated Binary Response (Wheeze in Children)
# ======================================================================

# 537 children were examined for wheeze every year from age 7 to 10. The variable `age` is centred at 9 years, and `smoke` records whether the mother smoked at the start of the study.

# ---- Task 6.1: Observed Proportions ------------------------------------

props_whz = with(df_whz, tapply(resp, list(Age = age + 9, Smoke = smoke), mean))
counts = table(tapply(df_whz$resp, df_whz$id, sum))

# Correlation between the responses of a child at different ages
wide = reshape(df_whz[, c("id", "age", "resp")], idvar = "id", timevar = "age", direction = "wide")
cors = cor(wide[, -1])

print(round(props_whz, 3))
writeLines("")
print("Number of years with wheeze per child:")
print(counts)
writeLines("")
print(round(cors, 3))

# Wheeze becomes less common with age. The responses of the same child are clearly correlated, between 0.31 and 0.44.

# ---- Task 6.2: Generalised Estimating Equations (GEE) ------------------

# Observations of the same child are correlated. GEE models the probability of the population and accounts for the correlation with a working correlation structure and robust standard errors.

model_glm = glm(resp ~ age + smoke, family = binomial, data = df_whz)

calc_gee = function(formula, corstr) {
  return(geeglm(formula, family = binomial, data = df_whz, id = id, corstr = corstr, std.err = "san.se"))
}

corstrs = c("independence", "exchangeable", "ar1", "unstructured")
models_gee = lapply(setNames(corstrs, corstrs), function(s) calc_gee(resp ~ age + smoke, s))
model_gee = models_gee[["exchangeable"]]

print(summary(model_gee))

df_comp = data.frame(
  Model    = c("Logistic regression (independence assumed)", paste("GEE,", corstrs)),
  Age      = c(coef(model_glm)[2], sapply(models_gee, function(m) coef(m)[2])),
  SE_Age   = c(sqrt(vcov(model_glm)[2, 2]), sapply(models_gee, function(m) sqrt(vcov(m)[2, 2]))),
  Smoke    = c(coef(model_glm)[3], sapply(models_gee, function(m) coef(m)[3])),
  SE_Smoke = c(sqrt(vcov(model_glm)[3, 3]), sapply(models_gee, function(m) sqrt(vcov(m)[3, 3])))
)
df_comp$p_Smoke = 2 * pnorm(-abs(df_comp$Smoke / df_comp$SE_Smoke))

print(df_comp, row.names = FALSE, digits = 3)
writeLines("")
print("Wald test of an interaction between age and smoking:")
print(summary(calc_gee(resp ~ age * smoke, "exchangeable"))$coefficients["age:smoke", ])

# - **Ignoring the correlation changes the conclusion about smoking.** Ordinary logistic regression gives a standard error of 0.12 and a p-value of 0.03. With robust standard errors it is 0.18 and the effect is not significant (p = 0.14). Smoking is fixed for each child, so the four observations of a child carry much less than four independent pieces of information about it.
# - For age, which changes within a child, the standard error becomes smaller (0.044 against 0.054).
# - The estimates are similar for all four working correlation structures.
# - There is no evidence of an interaction between age and smoking (p = 0.42).

# ---- Task 6.3: Odds Ratios ---------------------------------------------

beta = coef(model_gee)
covs = as.matrix(vcov(model_gee))

ors_whz = rbind(
  "One year older"                            = calc_or(beta, covs, c(0, 1, 0)),
  "Smoking vs non-smoking mother"             = calc_or(beta, covs, c(0, 0, 1)),
  "Age 10, smoking vs age 9, non-smoking"     = calc_or(beta, covs, c(0, 1, 1))
)
# Standard error of the odds ratio of one year by the delta method
se_or_age = as.numeric(exp(beta[2]) * sqrt(covs[2, 2]))

print(round(ors_whz, 3))
writeLines("")
print(paste("Standard error of the odds ratio of one year:", round(se_or_age, 4)))

ages = 7:10
plot(ages, props_whz[, "0"], pch = 16, col = COLS_SMOKE[1], ylim = c(0.05, 0.28), xaxt = "n", xlab = "Age", ylab = "Probability of Wheeze", main = "Observed Proportions and GEE Fit")
axis(1, at = ages)
points(ages, props_whz[, "1"], pch = 16, col = COLS_SMOKE[2])
for (s in 0:1) {
  lines(ages, predict(model_gee, data.frame(age = ages - 9, smoke = s), type = "response"), col = COLS_SMOKE[s + 1], lwd = 2)
}
legend("topright", legend = c("Non-smoking mother", "Smoking mother"), col = COLS_SMOKE, pch = 16, lty = 1, bty = "n")

# Each year of age multiplies the odds of wheeze by 0.89. The estimate for a smoking mother is 1.30, but its interval (0.92 to 1.85) includes 1.

# ======================================================================
# Task 7: Summary
# ======================================================================

# | Data            | Structure of the response          | Model used                               |
# |-----------------|------------------------------------|------------------------------------------|
# | Beetles         | Grouped binary                     | Binomial GLM, complementary log-log link |
# | Attitudes       | Grouped binary, ordered predictor  | Logistic regression, education * sex     |
# | Death penalty   | Three-way contingency table        | Log-linear and logistic models           |
# | Pneumoconiosis  | Ordered categories                 | Proportional odds model with log(year)   |
# | Wheeze          | Repeated binary                    | GEE with exchangeable correlation        |
