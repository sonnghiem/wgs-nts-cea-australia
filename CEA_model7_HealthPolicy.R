################################################################################
# CEA_model6_THPI.R -- Salmonella WGS cost-effectiveness analysis
# Corrected specification, 2023-24 Australian dollars. Supersedes CEA_model5_2026.R.
#
# WHAT CHANGED vs CEA_model2_BCEA.R, and why:
#  1. DOUBLE COUNT REMOVED. v2 netted averted illness cost into dC and then
#     re-credited it as dE*wtp with wtp = cost of illness per case. The
#     cases-averted outcome is now reported as a COST-CONSEQUENCE (net cost +
#     cases averted, no threshold); cost-effectiveness is assessed on QALYs only.
#  2. FULL UNCERTAINTY PROPAGATION. v2 collapsed the under-reporting, foodborne
#     and domestic multipliers to their means before drawing Cases, so none of
#     their uncertainty reached the credible intervals. Now propagated per draw.
#  3. THRESHOLD. v2 hard-coded k.qaly = 59053 while tabulating it as uncertain.
#     Primary threshold is now Edney et al. (inflated); Pichon-Riviere is an
#     upper-bound scenario; a CEAC is reported across the whole range.
#  4. BASE CASE is isolate-based typing cost (notification is isolate-based);
#     the all-illness denominator is retained as a conservative scenario.
#  5. DIRECT COST PER CASE sampled directly rather than as the ratio of two
#     independently drawn log-normals (which inflated its mean ~3%).
#  6. VOI rebuilt on the QALY outcome, population-scaled, with EVPPI by
#     parameter. Figure 3 in v2 was built on the contaminated case outcome.
#  7. CEAC added (v2 Methods claimed one; no figure existed).
#
# ADDED IN v4:
#  8. PRICE-YEAR INFLATION to 2026 A$ (Sep quarter). PPP entered in the
#     manuscript direction (A$1.00 = US$x). The run prints which deflator each
#     inflator used and warns whenever it is not the preferred one.
#
# ADDED IN v5:
# 13. DEFLATOR REPLACED. The AIHW Total Health Price Index (Health Expenditure
#     Australia 2023-24, Table 39a) replaces the ABS CPI. THPI deflates health
#     EXPENDITURE, which is what this model costs; ABS CPI health measures
#     household out-of-pocket prices, and is in any case discontinuous over the
#     study period. Reference year becomes 2023-24. Edney et al. maps exactly
#     onto the 2015-16 financial year, so no quarter-anchoring is needed and no
#     chaining or rate assumption survives anywhere in the pipeline. ABS All
#     groups CPI is retained as a one-switch sensitivity.
#
# SUPERSEDED IN v6:
# 11. (v5) CHAINED HEALTH DEFLATOR. The ABS move to a monthly CPI leaves no single
#     continuous Health-group series over 2016-2026, so the quarterly Health
#     index (archived 6401.0 Table 7) is spliced to the monthly Health index
#     (6401.0 Table 3, A130389989T, Apr 2024 - Sep 2026) averaged to quarters.
#     Monthly leg is embedded; the quarterly leg is the one input still needed.
#     Falls back to All groups CPI, then to a rate assumption, reporting which.
# 12. Source periods are now QUARTERS ("YYYY-MM"), not years, so Sep-to-Sep
#     intervals are exact and the Edney anchor is explicit.
#  9. Scientific-notation defects fixed in the parameter tables and the axis
#     formatter (14110 no longer renders as "1.411e+04"; 4e+06 as "$4,000,000").
# 10. Console now reports 2026 unit costs and the break-even burden.
#
# ADDED IN v7 (Health Policy resubmission):
# 14. DALY OUTCOME. DALY loss per NTS case from Gibney et al. 2014 (IJID 28:176-85,
#     Table 3, Salmonella incl. ReA and IBS): point estimate 54.1/1000 cases,
#     95% CrI 32.2-88.0 (their PERT mean 59.8). Fitted as a 3-point least-squares
#     log-normal, consistent with the under-reporting multiplier.
# 16. TYPING PRACTICE switch (PARALLEL_TYPING). Base case now charges the WGS arm
#     for WGS plus conventional typing (current practice); replacement is the
#     post-transition scenario. MLVA dropped from the main table (comparator
#     cost cancels under parallel typing).
# 15. MAIN-TEXT TABLE 2 recast as a cost-consequence table for a policy audience:
#     illnesses, DALYs and QALYs averted, net cost, and net cost per illness /
#     DALY / QALY (ratio of means, descriptive; no threshold applied). Rows
#     include the two reduced-effect attribution scenarios. INMB and P(CE) move
#     to Appendix Table A_CE.
#
# Outputs -> ./Rout/ : Table1_parameters.csv, Table2_health.csv, Table3_economic.csv, TableA_CE_threshold.csv,
#   TableS1_distributions.csv, TableS2_panelA.csv, TableS2_panelB.csv,
#   TableS3_voi.csv, Figure1.png .. Figure4.png
#
# Requires: base R, ggplot2. Optional: mgcv (EVPPI, falls back to loess),
#   gridExtra (multi-panel figures). BCEA is no longer required.
################################################################################

set.seed(12345)
N     <- 10000                     # Monte Carlo draws
z975  <- qnorm(0.975)

################################################################################
## PART 0. ANALYSIS SETTINGS  -- SN: set these before the final run
################################################################################

## --- Currency and price year (CHEERS item 17) --------------------------------
## All costs are expressed in Australian dollars at PRICE_YEAR prices.
##
## TWO WAYS TO SET THE INFLATORS. Method A is preferred and is what should be
## used for the final submitted run; Method B is the documented fallback.
##
##   A. ABS INDEX VALUES (preferred). Enter the ABS consumer price index,
##      HEALTH GROUP index numbers (ABS 6401.0, Tables 1-2, weighted average of
##      eight capital cities) for the reference quarter of each source year and
##      for the PRICE_YEAR reference quarter. Inflators are then the ratio of
##      index values and no rate assumption is needed. Leave any entry as NA to
##      fall back to Method B for that source.
##
##   B. CONSTANT ANNUAL RATE (fallback). A single assumed annual increase in the
##      health-group CPI applied over the interval. 3.0% is consistent with ABS
##      health-group annual movements reported through 2026 (3.0%-4.0%), but it
##      IS AN ASSUMPTION, not an index lookup, and must be labelled as such in
##      the manuscript if used.
##
## EVERY cost in the model, the threshold, and therefore every reported result
## scales directly with these factors. Verify before the final run.

PRICE_FY    <- "2023-24"      # AIHW THPI reference year (= 100 by construction)
PRICE_LABEL <- "2023-24"      # used in table headers and axis labels
PRICE_YEAR  <- 2024           # numeric, retained for any %d label

## --- DEFLATOR ----------------------------------------------------------------
## "thpi" (base case): AIHW Total Health Price Index, an implicit price deflator
##   for health EXPENDITURE. This is the right concept for the costs in this
##   model, which are provider-side (laboratory consumables, labour, equipment,
##   overheads) and health-system treatment costs. The ABS CPI health group
##   measures household OUT-OF-POCKET prices and is not the right concept; it is
##   also discontinuous over 2016-2026 because of the ABS move to a monthly CPI.
##   Source: AIHW, Health Expenditure Australia 2023-24, Table 39a.
## "abs_allgroups" (sensitivity): ABS quarterly All groups CPI to Sep 2026
##   (6401.0 Table 17, A2325846C). Continuous but not health-specific. Reported
##   in the appendix so the choice of deflator is shown not to drive the result.
DEFLATOR <- "thpi"            # "thpi" | "abs_allgroups"

## -- AIHW Total Health Price Index, 2013-14 to 2023-24, 2023-24 = 100 ---------
THPI <- c("2013-14"= 77.7, "2014-15"= 78.9, "2015-16"= 80.4, "2016-17"= 82.2,
          "2017-18"= 83.7, "2018-19"= 85.3, "2019-20"= 87.1, "2020-21"= 88.8,
          "2021-22"= 91.5, "2022-23"= 95.3, "2023-24"=100.0)

## Financial year each input is expressed in.
SOURCE_FY <- list(
  phl   = "2022-23",   # PHL cost survey, fielded first half of calendar 2023
  ford  = "2019-20",   # Ford et al., costs circa calendar 2019
  glass = "2019-20",   # Glass et al., "circa 2019"
  edney = "2015-16"    # Edney et al., stated 2015-16 dollars - exact FY match
)

## -- Sensitivity path: ABS quarterly All groups CPI, 6401.0 Table 17 ---------
PRICE_QUARTER <- "2026-09"
ALLGROUPS_Q <- c("2016-09"= 75.98, "2019-09"= 80.15,
                 "2023-09"= 93.94, "2026-09"=103.64)
SOURCE_QUARTER <- list(phl = "2023-09", ford = "2019-09",
                       glass = "2019-09", edney = "2016-09")

## -- Derive the inflators -----------------------------------------------------
pick <- function(idx, k) { v <- idx[k]; if (length(v) == 0) NA_real_ else unname(v) }
infl_for <- function(nm) {
  if (DEFLATOR == "thpi") {
    a <- pick(THPI, SOURCE_FY[[nm]]); b <- pick(THPI, PRICE_FY)
    if (!is.na(a) && !is.na(b))
      return(list(f = b/a, method = sprintf("AIHW THPI %s", SOURCE_FY[[nm]])))
    stop(sprintf("THPI has no entry for '%s' or '%s'", SOURCE_FY[[nm]], PRICE_FY))
  }
  a <- pick(ALLGROUPS_Q, SOURCE_QUARTER[[nm]]); b <- pick(ALLGROUPS_Q, PRICE_QUARTER)
  if (!is.na(a) && !is.na(b))
    return(list(f = b/a, method = sprintf("ABS all groups %s", SOURCE_QUARTER[[nm]])))
  stop(sprintf("All groups index has no entry for '%s' or '%s'",
               SOURCE_QUARTER[[nm]], PRICE_QUARTER))
}
if (DEFLATOR == "abs_allgroups") { PRICE_LABEL <- "2026"; PRICE_YEAR <- 2026 }
.infl       <- lapply(stats::setNames(names(SOURCE_FY), names(SOURCE_FY)), infl_for)
INFL        <- lapply(.infl, function(x) x$f)
INFL_METHOD <- vapply(.infl, function(x) x$method, character(1))

## NOTE ON THE SOCIETAL COST. P$soc blends direct healthcare and productivity
## components, so strictly the productivity share should be inflated by the ABS
## Wage Price Index rather than the health CPI. The published estimate is not
## decomposed, so the health CPI is applied to the whole parameter. This affects
## only the societal scenario, which is reported in the appendix.  [SN: note]

## OECD purchasing power parity for GDP at PRICE_YEAR. Stated in the direction
## used in the manuscript (A$1.00 buys US$x), then inverted for internal use.
## Used ONLY to (a) convert the Pichon-Riviere threshold, published in US
## dollars, and (b) report US-dollar equivalents. Market exchange rates are NOT
## appropriate here.
PPP_USD_PER_AUD <- 0.70                      # A$1.00 = US$0.70   [SN: verify]
PPP_AUD_PER_USD <- 1 / PPP_USD_PER_AUD       # derived; do not edit directly

## --- Cost-effectiveness thresholds (A$ per QALY) -----------------------------
## Primary: empirical reference ICER for the Australian health system,
##   Edney et al. 2018, A$28,033/QALY, inflated to PRICE_YEAR.
## Upper bound: Pichon-Riviere et al. 2023, US$59,053/QALY, converted via PPP.
LAMBDA_PRIMARY <- 28033 * INFL$edney
## v7: Pichon-Riviere et al. 2023 value for Australia, US$49,211 (2019 prices),
## converted to A$ 2024 at PPP with the CCEMG-EPPI-Centre Cost Converter = A$85,519.
## (v6 used US$59,053 x 1/0.70 = A$84,361, which did not match the manuscript.)
LAMBDA_UPPER   <- 85519

## --- Structural switches -----------------------------------------------------
BASE_ISOLATE <- TRUE        # TRUE = typing charged to notified isolates (base case)
## v7: TYPING PRACTICE. WGS currently runs ALONGSIDE phenotypic serotyping (degree
## of replacement varies by jurisdiction; full replacement expected c. 2030), and
## the 11.6% effect was measured under that practice. Base case: PARALLEL, i.e.
## the WGS arm pays WGS + conventional typing, so the incremental typing cost per
## isolate is the full WGS cost. REPLACEMENT (WGS instead of conventional typing)
## is the post-transition scenario.
PARALLEL_TYPING <- TRUE
DIRECT_MODE  <- "direct"    # "direct" = sample direct healthcare cost/case directly
                            # "share"  = legacy v2 behaviour (ratio of two log-normals)

## --- Value of information ----------------------------------------------------
VOI_HORIZON <- 10           # years the adoption decision is expected to hold
VOI_DISCOUNT<- 0.05         # annual discount rate for population-scaled EVPI

################################################################################
## PART A. DISTRIBUTION SAMPLERS   (report = TRUE returns the fitted summary)
################################################################################

# Log-normal pinned to the reported MEAN (most cost parameters).
sim.rlnorm <- function(n, m, low, hi, ci = 0.95, report = FALSE) {
  z <- qnorm(1 - (1 - ci)/2)
  sdlog   <- (log(hi) - log(low))/(2*z)
  meanlog <- log(m) - sdlog^2/2
  if (report) return(c(meanlog = meanlog, sdlog = sdlog,
                       mean = exp(meanlog + sdlog^2/2), median = exp(meanlog),
                       p2.5 = exp(meanlog - z*sdlog), p97.5 = exp(meanlog + z*sdlog)))
  rlnorm(n, meanlog, sdlog)
}

# Log-normal, 3-point least squares (for intervals not log-symmetric about the mean).
find_lognorm_params <- function(M, Lower, Upper, ci = 0.95) {
  qL <- qnorm((1 - ci)/2); qH <- qnorm(1 - (1 - ci)/2)
  fn <- function(p) { mu <- p[1]; s <- p[2]; if (s <= 0) return(Inf)
                      (exp(mu) - M)^2 + (exp(mu + s*qL) - Lower)^2 + (exp(mu + s*qH) - Upper)^2 }
  r <- optim(c(log(M), (log(Upper) - log(Lower))/(2*qH)), fn,
             method = "L-BFGS-B", lower = c(-Inf, 1e-6))
  list(mu = r$par[1], sigma = r$par[2])
}
sim.lognorm <- function(n, M, Lower, Upper, ci = 0.95, report = FALSE) {
  p <- find_lognorm_params(M, Lower, Upper, ci)
  if (report) return(c(meanlog = p$mu, sdlog = p$sigma,
                       mean = exp(p$mu + p$sigma^2/2), median = exp(p$mu),
                       p2.5 = exp(p$mu - z975*p$sigma), p97.5 = exp(p$mu + z975*p$sigma)))
  rlnorm(n, p$mu, p$sigma)
}

# Beta, mean pinned exactly, interval matched by least squares.
beta_params <- function(M, Lower, Upper, ci = 0.95) {
  f <- function(a) { b <- a*(1 - M)/M
                     (qbeta((1 - ci)/2, a, b) - Lower)^2 + (qbeta(1 - (1 - ci)/2, a, b) - Upper)^2 }
  a <- optimize(f, c(0.1, 1e5))$minimum
  list(alpha = a, beta = a*(1 - M)/M)
}
sim.beta <- function(n, M, Lower, Upper, ci = 0.95, report = FALSE) {
  p <- beta_params(M, Lower, Upper, ci)
  if (report) return(c(alpha = p$alpha, beta = p$beta,
                       mean = p$alpha/(p$alpha + p$beta), median = qbeta(.5, p$alpha, p$beta),
                       p2.5 = qbeta(.025, p$alpha, p$beta), p97.5 = qbeta(.975, p$alpha, p$beta)))
  rbeta(n, p$alpha, p$beta)
}

# Gamma (method of moments) and logit-normal: alternative families for Panel A.
sim.gamma <- function(n, m, low, hi, ci = 0.95, report = FALSE) {
  z <- qnorm(1 - (1 - ci)/2); sd <- (hi - low)/(2*z)
  shape <- m^2/sd^2; rate <- m/sd^2
  if (report) return(c(shape = shape, rate = rate, mean = shape/rate,
                       median = qgamma(.5, shape, rate = rate),
                       p2.5 = qgamma(.025, shape, rate = rate), p97.5 = qgamma(.975, shape, rate = rate)))
  rgamma(n, shape = shape, rate = rate)
}
sim.logitnorm <- function(n, M, Lower, Upper, ci = 0.95, report = FALSE) {
  qL <- qnorm((1 - ci)/2); qH <- qnorm(1 - (1 - ci)/2)
  lg <- function(x) log(x/(1 - x)); il <- function(x) 1/(1 + exp(-x))
  fn <- function(p) { mu <- p[1]; s <- p[2]; if (s <= 0) return(Inf)
                      (il(mu) - M)^2 + (il(mu + s*qL) - Lower)^2 + (il(mu + s*qH) - Upper)^2 }
  r <- optim(c(lg(M), (lg(Upper) - lg(Lower))/(2*qH)), fn, method = "L-BFGS-B", lower = c(-Inf, 1e-6))
  mu <- r$par[1]; s <- r$par[2]
  if (report) return(c(mu = mu, sigma = s, mean = mean(il(rnorm(1e5, mu, s))),
                       median = il(mu), p2.5 = il(mu + s*qL), p97.5 = il(mu + s*qH)))
  il(rnorm(n, mu, s))
}

mean.ci <- function(x, CI = 0.95) { a <- (1 - CI)/2
  c(mean = mean(x), lower = unname(quantile(x, a)), upper = unname(quantile(x, 1 - a))) }

################################################################################
## PART B. MODEL PARAMETERS (mean, lower, upper), in A$ at PRICE_YEAR
################################################################################
P <- list(
  nndss = c(14110, 11169, 18640),      # observed NTS notifications/yr   log-normal
  under = c(7.0, 4.0, 16.0),           # under-reporting multiplier      log-normal (3-pt LS)
  food  = c(0.72, 0.50, 0.87),         # foodborne multiplier            beta
  dom   = c(0.85, 0.70, 0.95),         # domestically-acquired multiplier beta
  eff   = c(0.116, 0.079, 0.175),      # WGS effect (proportional)       beta
  qaly  = c(0.0163, 0.0130, 0.0196),   # QALY loss per case (+-20% assumed) beta
  daly  = c(0.0541, 0.0322, 0.0880),   # DALY loss per case, Gibney 2014    log-normal (3-pt LS)
  hosp  = c(0.1367, 0.1094, 0.1640),   # P(hospitalised or ED-treated), Gibney 2014 Table 2
                                       #   (9,742/71,255; includes half of non-admitted ED
                                       #   presentations); +-20% ASSUMED, no interval published
  cfr   = c(0.00126, 0.00114, 0.00152),# case-fatality, Gibney 2014 (126/100,000); interval =
                                       #   published range cited by Gibney (114-152/100,000)
  hc    = c(220.2, 98.6, 417.4) * INFL$glass,   # direct healthcare cost/case
  soc   = c(1339.6, 760.1, 2394.9) * INFL$ford, # societal cost/case
  sero.phl = c(40.0, 27.6,  58.7)  * INFL$phl,
  mlva.phl = c(52.4, 27.6,  72.4)  * INFL$phl,
  wgs.phl  = c(98.1, 69.0, 110.4)  * INFL$phl,
  sero.frd = c(51.7, 16.9,  98.1)  * INFL$ford,
  mlva.frd = c(64.2, 30.0, 117.1)  * INFL$ford,
  wgs.frd  = c(101.4, 89.0, 117.1) * INFL$ford,
  # legacy direct-cost share (numerator/denominator), used only if DIRECT_MODE == "share"
  dcost.num = c(22.4, 16.8, 30.8), dcost.den = c(140, 102, 201)
)

################################################################################
## PART C. SIMULATION
##   Cases is now the ELEMENT-WISE product of the notification and multiplier
##   draws, so multiplier uncertainty propagates (v2 used their means).
################################################################################
draw_inputs <- function(alt = FALSE) {
  LN <- if (alt) sim.gamma     else sim.rlnorm      # counts and costs
  BT <- if (alt) sim.logitnorm else sim.beta        # proportions

  nndss <- LN(N, P$nndss[1], P$nndss[2], P$nndss[3])
  under <- if (alt) sim.gamma(N, P$under[1], P$under[2], P$under[3])
           else     sim.lognorm(N, P$under[1], P$under[2], P$under[3])
  food  <- BT(N, P$food[1], P$food[2], P$food[3])
  dom   <- BT(N, P$dom[1],  P$dom[2],  P$dom[3])
  eff   <- BT(N, P$eff[1],  P$eff[2],  P$eff[3])
  qaly  <- BT(N, P$qaly[1], P$qaly[2], P$qaly[3])

  Cases <- nndss * under * food * dom               # (1) full propagation

  soc <- LN(N, P$soc[1], P$soc[2], P$soc[3])
  hc  <- if (DIRECT_MODE == "direct") LN(N, P$hc[1], P$hc[2], P$hc[3]) else
         soc * (LN(N, P$dcost.num[1], P$dcost.num[2], P$dcost.num[3]) /
                LN(N, P$dcost.den[1], P$dcost.den[2], P$dcost.den[3]))

  cost <- list(
    sero.phl = LN(N, P$sero.phl[1], P$sero.phl[2], P$sero.phl[3]),
    mlva.phl = LN(N, P$mlva.phl[1], P$mlva.phl[2], P$mlva.phl[3]),
    wgs.phl  = LN(N, P$wgs.phl[1],  P$wgs.phl[2],  P$wgs.phl[3]),
    sero.frd = LN(N, P$sero.frd[1], P$sero.frd[2], P$sero.frd[3]),
    mlva.frd = LN(N, P$mlva.frd[1], P$mlva.frd[2], P$mlva.frd[3]),
    wgs.frd  = LN(N, P$wgs.frd[1],  P$wgs.frd[2],  P$wgs.frd[3]))

  # v7: DALY drawn from its own seeded stream and the global RNG state restored,
  # so every v6 result (incl. Panel A and attribution draws) reproduces exactly.
  .rs <- get(".Random.seed", envir = globalenv())
  set.seed(if (alt) 20142 else 2014)
  daly  <- if (alt) sim.gamma(N, P$daly[1], P$daly[2], P$daly[3])
           else     sim.lognorm(N, P$daly[1], P$daly[2], P$daly[3])
  hosp  <- BT(N, P$hosp[1], P$hosp[2], P$hosp[3])
  cfr   <- BT(N, P$cfr[1],  P$cfr[2],  P$cfr[3])
  assign(".Random.seed", .rs, envir = globalenv())

  list(Cases = Cases, typed = nndss, under = under, food = food, dom = dom,
       eff = eff, qaly = qaly, daly = daly, hosp = hosp, cfr = cfr, soc = soc, hc = hc, cost = cost)
}
D <- draw_inputs(alt = FALSE)

################################################################################
## PART D. SCENARIO EVALUATION
##   Cost of illness sits in BOTH arms, so dC is the incremental cost NET of
##   averted illness costs. Cost-effectiveness is therefore assessed on QALYs
##   against a willingness to pay for health; the cases-averted outcome is a
##   cost-consequence and is NOT evaluated against a threshold (doing so would
##   credit the averted-cost offset twice -- this was the v2 error).
################################################################################
run_scenario <- function(d, wgs.cost, tradi.cost, perspective = "healthcare",
                         isolate = BASE_ISOLATE, lambda = LAMBDA_PRIMARY,
                         parallel = PARALLEL_TYPING) {
  if (parallel) wgs.cost <- wgs.cost + tradi.cost  # WGS arm also pays conventional typing
  cpc <- if (perspective == "societal") d$soc else d$hc
  if (isolate) {                                  # typing charged to notified isolates
    cW <- cpc * d$Cases * (1 - d$eff) + wgs.cost   * d$typed
    cT <- cpc * d$Cases               + tradi.cost * d$typed
  } else {                                        # conservative: typing on all illnesses
    cW <- (cpc + wgs.cost)   * d$Cases * (1 - d$eff)
    cT <- (cpc + tradi.cost) * d$Cases
  }
  dC <- cW - cT
  dE <- d$Cases * d$eff                            # illnesses averted
  dQ <- d$Cases * d$qaly * d$eff                   # QALYs gained
  dD <- d$Cases * d$daly * d$eff                   # DALYs averted
  dH <- d$Cases * d$hosp * d$eff                   # hospitalisations / ED-treated illnesses averted
  dM <- d$Cases * d$cfr  * d$eff                   # deaths averted
  inmb <- dQ * lambda - dC
  list(dC = mean.ci(dC), dE = mean.ci(dE), dQ = mean.ci(dQ), dD = mean.ci(dD),
       dH = mean.ci(dH), dM = mean.ci(dM),
       inmb = mean.ci(inmb),
       icer.qaly = mean(dC)/mean(dQ),
       net.cost.per.case = mean(dC)/mean(dE),      # descriptive only, no threshold
       net.cost.per.daly = mean(dC)/mean(dD),      # descriptive only, no threshold
       p.inmb = mean(inmb > 0), p.saving = mean(dC < 0),
       raw = list(dC = dC, dE = dE, dQ = dQ, dD = dD, dH = dH, dM = dM))
}

################################################################################
## PART E. TABLE 2  (base case + scenarios)
################################################################################
scenarios <- list(
  list(name = "Base case (WGS alongside serotyping, isolate costing, healthcare)", w = "wgs.phl", t = "sero.phl", p = "healthcare", iso = TRUE),
  list(name = "Conservative: typing charged to all illnesses",       w = "wgs.phl", t = "sero.phl", p = "healthcare", iso = FALSE),
  list(name = "MLVA comparator (equals base case under parallel typing)", w = "wgs.phl", t = "mlva.phl", p = "healthcare", iso = TRUE),
  list(name = "Societal perspective",                                w = "wgs.phl", t = "sero.phl", p = "societal",   iso = TRUE),
  list(name = "Ford et al. unit costs",                              w = "wgs.frd", t = "sero.frd", p = "healthcare", iso = TRUE),
  list(name = "After transition: WGS replaces conventional typing",  w = "wgs.phl", t = "sero.phl", p = "healthcare", iso = TRUE,  par = FALSE),
  list(name = "After transition, conservative costing",              w = "wgs.phl", t = "sero.phl", p = "healthcare", iso = FALSE, par = FALSE)
)
par_of <- function(s) if (is.null(s$par)) PARALLEL_TYPING else s$par
fmt <- function(v) sprintf("%s [%s, %s]", format(round(v[1]), big.mark = ","),
                           format(round(v[2]), big.mark = ","), format(round(v[3]), big.mark = ","))
## Appendix Table A_CE: threshold-based results (INMB, P(CE)) for the
## health-economics reader; the v6 main table, unchanged in content.
TableA_CE <- do.call(rbind, lapply(scenarios, function(s) {
  r <- run_scenario(D, D$cost[[s$w]], D$cost[[s$t]], s$p, s$iso, LAMBDA_PRIMARY, par_of(s))
  data.frame(Scenario = s$name,
             Incremental_cost = fmt(r$dC),
             Cases_averted    = fmt(r$dE),
             QALYs_gained     = fmt(r$dQ),
             ICER_per_QALY    = ifelse(mean(r$raw$dC) < 0, "Dominant", format(round(r$icer.qaly), big.mark = ",")),
             INMB             = fmt(r$inmb),
             P_cost_effective = sprintf("%.1f%%", 100*r$p.inmb),
             P_cost_saving    = sprintf("%.1f%%", 100*r$p.saving),
             P_CE_upper       = sprintf("%.1f%%", 100*mean(r$raw$dQ*LAMBDA_UPPER - r$raw$dC > 0)),
             stringsAsFactors = FALSE)
}))

## v7 MAIN-TEXT TABLE 2: cost-consequence presentation for a policy audience.
## Healthcare perspective throughout (societal stays in the appendix). Ratios
## are ratios of means; where mean net cost < 0 the cell reads "Saves money".
## Costs rounded to A$1,000, ratios to A$100 (simulation error, Appendix 2).
r1k  <- function(x) format(round(x, -3), big.mark = ",", scientific = FALSE, trim = TRUE)
r100 <- function(x) format(round(x, -2), big.mark = ",", scientific = FALSE, trim = TRUE)
rint <- function(x) format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE)
ci_n <- function(v) sprintf("%s [%s; %s]", rint(v[1]), rint(v[2]), rint(v[3]))
ci_c <- function(v) sprintf("%s [%s; %s]", r1k(v[1]), r1k(v[2]), r1k(v[3]))
r10  <- function(x) format(round(x, -1), big.mark = ",", scientific = FALSE, trim = TRUE)
ratio <- function(dC, x, rf = r100) if (dC < 0) "Saves money on average" else rf(dC / x)


################################################################################
## PART F. TABLE 1 (parameters) and TABLE S1 (fitted distributions)
################################################################################
param_report <- function(label, dist, m, low, hi) {
  s <- switch(dist, lognorm.mean = sim.rlnorm(1, m, low, hi, report = TRUE),
                    lognorm.ls   = sim.lognorm(1, m, low, hi, report = TRUE),
                    beta         = sim.beta(1, m, low, hi, report = TRUE))
  fit <- if (dist %in% c("lognorm.mean","lognorm.ls"))
           sprintf("meanlog=%.3f, sdlog=%.3f", s[["meanlog"]], s[["sdlog"]])
         else sprintf("alpha=%.2f, beta=%.2f", s[["alpha"]], s[["beta"]])
  # %.4g renders 14110 as "1.411e+04"; sig() keeps large counts readable.
  sig <- function(x) if (abs(x) >= 1000) format(round(x), big.mark = ",", trim = TRUE,
                                                scientific = FALSE)
                     else format(signif(x, 4), trim = TRUE, scientific = FALSE)
  trio <- function(a, b, cc) sprintf("%s [%s, %s]", sig(a), sig(b), sig(cc))
  data.frame(Parameter = label, Distribution = dist,
             Reported = trio(m, low, hi), Fitted = fit,
             Realised = trio(s[["mean"]], s[["p2.5"]], s[["p97.5"]]),
             stringsAsFactors = FALSE)
}
TableS1 <- rbind(
  param_report("Observed NTS notifications/yr",          "lognorm.mean", P$nndss[1], P$nndss[2], P$nndss[3]),
  param_report("Under-reporting multiplier",             "lognorm.ls",   P$under[1], P$under[2], P$under[3]),
  param_report("Foodborne multiplier",                   "beta",         P$food[1],  P$food[2],  P$food[3]),
  param_report("Domestically-acquired multiplier",       "beta",         P$dom[1],   P$dom[2],   P$dom[3]),
  param_report("Effect of WGS (proportional reduction)", "beta",         P$eff[1],   P$eff[2],   P$eff[3]),
  param_report("QALY loss per NTS case",                 "beta",         P$qaly[1],  P$qaly[2],  P$qaly[3]),
  param_report("DALY loss per NTS case",                 "lognorm.ls",   P$daly[1],  P$daly[2],  P$daly[3]),
  param_report("Proportion hospitalised or ED-treated",  "beta",         P$hosp[1],  P$hosp[2],  P$hosp[3]),
  param_report("Case-fatality proportion",               "beta",         P$cfr[1],   P$cfr[2],   P$cfr[3]),
  param_report("Direct healthcare cost per case (A$)",   "lognorm.mean", P$hc[1],    P$hc[2],    P$hc[3]),
  param_report("Societal cost per case (A$)",            "lognorm.mean", P$soc[1],   P$soc[2],   P$soc[3]),
  param_report("Serotyping cost, PHL (A$)",              "lognorm.mean", P$sero.phl[1], P$sero.phl[2], P$sero.phl[3]),
  param_report("MLVA cost, PHL (A$)",                    "lognorm.mean", P$mlva.phl[1], P$mlva.phl[2], P$mlva.phl[3]),
  param_report("WGS cost, PHL (A$)",                     "lognorm.mean", P$wgs.phl[1],  P$wgs.phl[2],  P$wgs.phl[3]),
  param_report("Serotyping cost, Ford (A$)",             "lognorm.mean", P$sero.frd[1], P$sero.frd[2], P$sero.frd[3]),
  param_report("MLVA cost, Ford (A$)",                   "lognorm.mean", P$mlva.frd[1], P$mlva.frd[2], P$mlva.frd[3]),
  param_report("WGS cost, Ford (A$)",                    "lognorm.mean", P$wgs.frd[1],  P$wgs.frd[2],  P$wgs.frd[3]))
TableS1$Realised_note <- "Realised = mean [2.5th, 97.5th] of the fitted distribution"

Table1 <- TableS1[, c("Parameter","Distribution","Reported")]
Table1$Source <- c("NNDSS", "Hall et al. 2008", "Vally et al. 2014", "Kirk et al. 2014",
  "Nghiem et al. 2025", "Batz et al. 2014 (+/-20% assumed)", "Gibney et al. 2014",
  "Gibney et al. 2014 (+/-20% assumed)", "Gibney et al. 2014",
  "Glass et al. 2023", "Ford et al. 2021", rep("PHL survey 2023", 3), rep("Ford et al. 2021", 3))
names(Table1)[3] <- sprintf("Mean [95%% interval], A$ %s", PRICE_LABEL)

################################################################################
## PART G. TABLE S2  Panel A: alternative distributions. Panel B: attribution.
################################################################################
Da <- draw_inputs(alt = TRUE)
panelA_row <- function(lab, d) {
  r <- run_scenario(d, d$cost$wgs.phl, d$cost$sero.phl, "healthcare", BASE_ISOLATE, LAMBDA_PRIMARY)
  data.frame(Assumption = lab, Incremental_cost = round(mean(r$raw$dC)),
             ICER_per_QALY = round(r$icer.qaly),
             P_cost_effective = sprintf("%.1f%%", 100*r$p.inmb), stringsAsFactors = FALSE)
}
S2A <- rbind(panelA_row("Base case (log-normal / beta)", D),
             panelA_row("Gamma (counts, costs) + logit-normal (proportions)", Da))

ATTRIB_EFF <- list()
# Conservative attribution: rescale the effect, holding its relative spread.
attrib <- function(effmean) {
  d <- D
  rel <- c(P$eff[2], P$eff[3]) / P$eff[1]
  d$eff <- if (isTRUE(all.equal(effmean, P$eff[1]))) D$eff else   # v7: base row = base draws
           sim.beta(N, effmean, max(1e-4, effmean*rel[1]), min(0.999, effmean*rel[2]))
  ATTRIB_EFF[[sprintf("%.3f", effmean)]] <<- d$eff  # v7: reused in main Table 2
  out <- function(p, iso) {
    r <- run_scenario(d, d$cost$wgs.phl, d$cost$sero.phl, p, iso, LAMBDA_PRIMARY)
    c(cost = mean(r$raw$dC), icer = r$icer.qaly, pce = r$p.inmb)
  }
  b <- out("healthcare", TRUE); cs <- out("healthcare", FALSE); so <- out("societal", TRUE)
  data.frame(Effect = sprintf("%.1f%%", 100*effmean),
             Base_cost = round(b["cost"]), Base_ICER = round(b["icer"]),
             Base_P_CE = sprintf("%.1f%%", 100*b["pce"]),
             Conservative_ICER = round(cs["icer"]), Societal_ICER = round(so["icer"]),
             row.names = NULL, stringsAsFactors = FALSE)
}
S2B <- rbind(attrib(0.116), attrib(0.079), attrib(0.058))

## v7 main-text Table 2 (built here so reduced-effect rows share S2B draws)
with_eff <- function(effmean) {                    # reuse attrib() draws exactly
  d <- D; d$eff <- ATTRIB_EFF[[sprintf("%.3f", effmean)]]; d
}
main_rows <- list(
  list(name = "Base case: WGS alongside serotyping, typing charged to isolates sequenced", d = D, w = "wgs.phl", t = "sero.phl", iso = TRUE),
  list(name = "Conservative costing: typing charged to all estimated illnesses", d = D, w = "wgs.phl", t = "sero.phl", iso = FALSE),
  list(name = "Alternative unit costs (Ford et al.)", d = D, w = "wgs.frd", t = "sero.frd", iso = TRUE),
  list(name = "Smaller effect: 7.9% (two-way fixed effects)", eff = 0.079, w = "wgs.phl", t = "sero.phl", iso = TRUE),
  list(name = "Half the observed effect: 5.8%", eff = 0.058, w = "wgs.phl", t = "sero.phl", iso = TRUE),
  list(name = "After transition: WGS replaces serotyping", d = D, w = "wgs.phl", t = "sero.phl", iso = TRUE, par = FALSE),
  list(name = "After transition, conservative costing", d = D, w = "wgs.phl", t = "sero.phl", iso = FALSE, par = FALSE))
eff_rows <- list(list(name = "Observed effect: 11.6% (base case)", eff = NULL),
                 list(name = "Smaller effect: 7.9% (two-way fixed effects)", eff = 0.079),
                 list(name = "Half the observed effect: 5.8%", eff = 0.058))
Table2H <- do.call(rbind, lapply(eff_rows, function(s) {
  d <- if (is.null(s$eff)) D else with_eff(s$eff)
  r <- run_scenario(d, d$cost$wgs.phl, d$cost$sero.phl, "healthcare", TRUE, LAMBDA_PRIMARY)
  data.frame(Effect = s$name, Illnesses_averted = ci_n(r$dE),
             Hospitalisations_or_ED_averted = ci_n(r$dH),
             Deaths_averted = sprintf("%.1f [%.1f; %.1f]", r$dM[1], r$dM[2], r$dM[3]),
             DALYs_averted = ci_n(r$dD), QALYs_gained = ci_n(r$dQ), stringsAsFactors = FALSE)
}))
Table2 <- do.call(rbind, lapply(main_rows, function(s) {
  d <- if (is.null(s$eff)) s$d else with_eff(s$eff)
  r <- run_scenario(d, d$cost[[s$w]], d$cost[[s$t]], "healthcare", s$iso, LAMBDA_PRIMARY, par_of(s))
  mC <- r$dC[1]
  data.frame(Scenario               = s$name,
             Net_cost_AUD           = ci_c(r$dC),
             Net_cost_per_illness   = ratio(mC, r$dE[1], r10),
             Net_cost_per_DALY      = ratio(mC, r$dD[1]),
             Net_cost_per_QALY      = ratio(mC, r$dQ[1]),
             P_saves_money          = sprintf("%.0f%%", 100*r$p.saving),
             stringsAsFactors = FALSE)
}))

################################################################################
## PART H. FIGURES
################################################################################
suppressMessages(library(ggplot2))
dir.create("Rout", showWarnings = FALSE)
base_thm <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
        legend.position = "bottom")
## Note: scientific = FALSE is required, or axis labels render as "4e+06".
dollar <- function(x) paste0(ifelse(x < 0, "-$", "$"),
                             format(abs(round(x)), big.mark = ",", trim = TRUE,
                                    scientific = FALSE))

BASE <- run_scenario(D, D$cost$wgs.phl, D$cost$sero.phl, "healthcare", BASE_ISOLATE, LAMBDA_PRIMARY)

## FIGURE 1 -- one-way sensitivity (tornado) on the ICER per QALY.
## Each parameter is fixed at its bound, all others at their means.
cpc0 <- mean(D$hc); eff0 <- mean(D$eff); qaly0 <- mean(D$qaly)
wgs0 <- P$wgs.phl[1]; sero0 <- P$sero.phl[1]; cas0 <- mean(D$Cases); typ0 <- mean(D$typed)
icer_q <- function(eff = eff0, wgs = wgs0, sero = sero0, cpc = cpc0, qaly = qaly0) {
  if (PARALLEL_TYPING) wgs <- wgs + sero            # comparator cost then cancels
  dC <- if (BASE_ISOLATE) -cpc*cas0*eff + (wgs - sero)*typ0
        else (cpc + wgs)*cas0*(1 - eff) - (cpc + sero)*cas0
  dC / (cas0 * qaly * eff)
}
b <- function(x) unname(quantile(x, c(.025, .975)))
params <- list(
  list(name = "Effect of WGS",            lo = P$eff[2],  hi = P$eff[3],  k = "pct", set = function(v) list(eff = v)),
  list(name = "QALY loss per case",       lo = P$qaly[2], hi = P$qaly[3], k = "num", set = function(v) list(qaly = v)),
  list(name = "Cost of illness per case", lo = b(D$hc)[1], hi = b(D$hc)[2], k = "usd", set = function(v) list(cpc = v)),
  list(name = "Cost of WGS",              lo = b(D$cost$wgs.phl)[1],  hi = b(D$cost$wgs.phl)[2],  k = "usd", set = function(v) list(wgs = v)),
  list(name = "Cost of comparator",       lo = b(D$cost$sero.phl)[1], hi = b(D$cost$sero.phl)[2], k = "usd", set = function(v) list(sero = v)))
if (PARALLEL_TYPING) params <- params[vapply(params, function(p) p$name != "Cost of comparator", logical(1))]
labf <- function(k, v) switch(k, pct = sprintf("%.1f%%", 100*v), usd = sprintf("$%.0f", v), sprintf("%.4f", v))
base_icer <- icer_q()
rows <- do.call(rbind, lapply(params, function(p) do.call(rbind, lapply(c("Lower","Upper"), function(bd) {
  v  <- if (bd == "Lower") p$lo else p$hi
  ic <- do.call(icer_q, p$set(v))
  data.frame(param = p$name, bound = bd, xmin = min(base_icer, ic), xmax = max(base_icer, ic),
             lab_x = (base_icer + ic)/2, label = labf(p$k, v), stringsAsFactors = FALSE)
}))))
ord <- tapply(rows$xmax - rows$xmin, rows$param, max)
rows$param <- factor(rows$param, levels = names(sort(ord)))
rows$yi <- as.integer(rows$param)
g1 <- ggplot(rows) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = yi - 0.4, ymax = yi + 0.4, fill = bound),
            colour = "grey25", linewidth = 0.2) +
  geom_vline(xintercept = base_icer, linewidth = 0.6) +
  geom_text(data = subset(rows, (xmax - xmin) > 0.06 * diff(range(c(rows$xmin, rows$xmax)))),
            aes(x = lab_x, y = yi, label = label), colour = "white", size = 3) +
  scale_fill_manual(values = c(Lower = "#C0392B", Upper = "#2471A3"), name = "Parameter bound") +
  scale_y_continuous(breaks = seq_along(levels(rows$param)), labels = levels(rows$param)) +
  scale_x_continuous(labels = dollar) +
  labs(x = sprintf("ICER (A$ %s per QALY gained); vertical line = base case", PRICE_LABEL), y = NULL) +
  base_thm + theme(panel.grid.major.y = element_blank())
ggsave("Rout/Figure1.png", g1, width = 9, height = 4.2, dpi = 300)

## FIGURE 2 -- cost-effectiveness plane (QALY outcome), 5,000 draws for legibility.
set.seed(99); fi <- sample(N, 5000)
pl <- data.frame(dQ = BASE$raw$dQ[fi], dC = BASE$raw$dC[fi])
g2 <- ggplot(pl, aes(dQ, dC)) +
  geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
  geom_point(alpha = 0.12, size = 0.5, colour = "#2471A3") +
  geom_abline(slope = LAMBDA_PRIMARY, intercept = 0, linetype = "dashed") +
  annotate("point", x = mean(BASE$raw$dQ), y = mean(BASE$raw$dC), colour = "#C0392B", size = 2.5) +
  annotate("text", x = Inf, y = -Inf, hjust = 1.05, vjust = -0.8, size = 3,
           label = sprintf("Dashed line: %s per QALY", dollar(LAMBDA_PRIMARY))) +
  scale_y_continuous(labels = dollar) +
  labs(x = "Incremental QALYs gained per year", y = sprintf("Incremental cost (A$ %s)", PRICE_LABEL)) +
  base_thm
ggsave("Rout/Figure2.png", g2, width = 6.5, height = 4.6, dpi = 300)

## FIGURE 3 -- cost-effectiveness acceptability curve, base case + key scenarios.
lam_grid <- seq(0, 1.2e5, length.out = 241)
ceac_for <- function(r) sapply(lam_grid, function(l) mean(r$raw$dQ*l - r$raw$dC > 0))
ceac <- rbind(
  data.frame(lambda = lam_grid, p = ceac_for(BASE), Scenario = "Base case"),
  data.frame(lambda = lam_grid,
             p = ceac_for(run_scenario(D, D$cost$wgs.phl, D$cost$sero.phl, "healthcare", FALSE)),
             Scenario = "Conservative costing"),
  data.frame(lambda = lam_grid,
             p = ceac_for(run_scenario(D, D$cost$wgs.phl, D$cost$sero.phl, "societal", TRUE)),
             Scenario = "Societal perspective"),
  data.frame(lambda = lam_grid,
             p = ceac_for(run_scenario(D, D$cost$wgs.phl, D$cost$sero.phl, "healthcare", TRUE, parallel = FALSE)),
             Scenario = "After transition (replacement)"))
g3 <- ggplot(ceac, aes(lambda, p, colour = Scenario)) + geom_line(linewidth = 0.7) +
  geom_vline(xintercept = LAMBDA_PRIMARY, linetype = "dashed", colour = "grey35") +
  geom_vline(xintercept = LAMBDA_UPPER,   linetype = "dotted", colour = "grey35") +
  scale_x_continuous(labels = dollar, breaks = seq(0, 1.2e5, 2e4),
                     expand = expansion(mult = c(0.02, 0.06))) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format(accuracy = 1)) +
  labs(x = sprintf("Willingness to pay (A$ %s per QALY)", PRICE_LABEL),
       y = "Probability cost-effective", colour = NULL) +
  base_thm
ggsave("Rout/Figure3.png", g3, width = 7, height = 4.6, dpi = 300)

## FIGURE 4 -- value of information on the QALY outcome.
## EVPI(lambda) = E[max(0, INMB)] - max(0, E[INMB]), scaled to the decision population.
pop_scale <- sum(1/(1 + VOI_DISCOUNT)^(0:(VOI_HORIZON - 1)))   # national annual model
evpi <- sapply(lam_grid, function(l) { inmb <- BASE$raw$dQ*l - BASE$raw$dC
                                       mean(pmax(0, inmb)) - max(0, mean(inmb)) })
g4 <- ggplot(data.frame(lambda = lam_grid, evpi = evpi * pop_scale), aes(lambda, evpi)) +
  geom_line(linewidth = 0.7, colour = "#2471A3") +
  geom_vline(xintercept = LAMBDA_PRIMARY, linetype = "dashed", colour = "grey35") +
  scale_x_continuous(labels = dollar, breaks = seq(0, 1.2e5, 2e4),
                     expand = expansion(mult = c(0.02, 0.06))) + scale_y_continuous(labels = dollar) +
  labs(x = sprintf("Willingness to pay (A$ %s per QALY)", PRICE_LABEL),
       y = sprintf("Population EVPI (%d years, %.0f%% discount)", VOI_HORIZON, 100*VOI_DISCOUNT)) +
  base_thm
ggsave("Rout/Figure4.png", g4, width = 6.5, height = 4.6, dpi = 300)

## EVPPI by parameter at the primary threshold (Strong, Oakley & Brennan 2014:
## non-parametric regression of INMB on the parameter of interest).
inmb0 <- BASE$raw$dQ * LAMBDA_PRIMARY - BASE$raw$dC
evppi_1 <- function(phi) {
  s  <- sample(N, min(N, 3e4))                     # subsample: GAM on 200k is slow
  y  <- inmb0[s]; x <- phi[s]
  fit <- tryCatch({ if (requireNamespace("mgcv", quietly = TRUE))
                      fitted(mgcv::gam(y ~ s(x))) else fitted(loess(y ~ x, span = 0.3)) },
                  error = function(e) fitted(lm(y ~ poly(x, 3))))
  max(0, mean(pmax(0, fit)) - max(0, mean(y)))
}
TableS3 <- data.frame(
  Parameter = c("Effect of WGS", "QALY loss per case", "Under-reporting multiplier",
                "Direct healthcare cost per case", "WGS unit cost", "Serotyping unit cost"),
  EVPPI_per_year = round(sapply(list(D$eff, D$qaly, D$under, D$hc, D$cost$wgs.phl, D$cost$sero.phl), evppi_1)),
  stringsAsFactors = FALSE)
TableS3$EVPPI_population <- round(TableS3$EVPPI_per_year * pop_scale)

################################################################################
## PART I. WRITE OUTPUTS + CONSOLE SUMMARY
################################################################################
write.csv(Table1,  "Rout/Table1_parameters.csv",     row.names = FALSE)
write.csv(Table2,  "Rout/Table3_economic.csv",        row.names = FALSE)
write.csv(TableA_CE, "Rout/TableA_CE_threshold.csv", row.names = FALSE)
write.csv(Table2H, "Rout/Table2_health.csv", row.names = FALSE)
write.csv(TableS1, "Rout/TableS1_distributions.csv", row.names = FALSE)
write.csv(S2A,     "Rout/TableS2_panelA.csv",        row.names = FALSE)
write.csv(S2B,     "Rout/TableS2_panelB.csv",        row.names = FALSE)
write.csv(TableS3, "Rout/TableS3_voi.csv",           row.names = FALSE)

cat("\n===== TABLE 2 HEALTH (main text, v7) =====\n"); print(Table2H, row.names = FALSE)
cat("\n===== TABLE 3 ECONOMIC (main text, v7) =====\n"); print(Table2, row.names = FALSE)
cat("\n===== APPENDIX TABLE A_CE (threshold-based) =====\n"); print(TableA_CE, row.names = FALSE)
cat("\n===== TABLE S2 Panel A =====\n"); print(S2A, row.names = FALSE)
cat("\n===== TABLE S2 Panel B =====\n"); print(S2B, row.names = FALSE)
cat("\n===== TABLE S3 (VOI) =====\n");   print(TableS3, row.names = FALSE)
cat("\n===== PRICE-YEAR INFLATION APPLIED =====\n")
print(data.frame(Source = names(INFL), Period = unlist(if (DEFLATOR == "thpi") SOURCE_FY else SOURCE_QUARTER),
                 Inflator = sprintf("%.4f", unlist(INFL)), Deflator = INFL_METHOD,
                 row.names = NULL), row.names = FALSE)
cat(sprintf("Reference period: %s (A$). Deflator: \"%s\".\n", PRICE_LABEL, DEFLATOR))
if (DEFLATOR != "thpi")
  cat("NOTE: running the sensitivity deflator (ABS All groups CPI), not the base\n",
      "      case. Set DEFLATOR <- \"thpi\" for the reported base case.\n", sep = "")
cat(sprintf("Unit costs, A$ %s: serotyping %s | MLVA %s | WGS %s | illness %s\n", PRICE_YEAR,
            dollar(P$sero.phl[1]), dollar(P$mlva.phl[1]), dollar(P$wgs.phl[1]), dollar(P$hc[1])))
cat(sprintf("PPP: A$1.00 = US$%.2f (A$%.4f per US$1.00)\n", PPP_USD_PER_AUD, PPP_AUD_PER_USD))
cat(sprintf("\nPrice year: A$ %s | primary threshold: %s/QALY | upper bound: %s/QALY\n",
            PRICE_YEAR, dollar(LAMBDA_PRIMARY), dollar(LAMBDA_UPPER)))
## Break-even burden: the illness count at which the base case turns cost-saving.
.be <- (P$wgs.phl[1] - if (PARALLEL_TYPING) 0 else P$sero.phl[1]) * P$nndss[1] / (P$hc[1] * P$eff[1])
.be_rep <- (P$wgs.phl[1] - P$sero.phl[1]) * P$nndss[1] / (P$hc[1] * P$eff[1])
cat(sprintf("Break-even after transition (replacement): %s illnesses/yr (multiplier %.2f); P(burden > break-even) base %.0f%%, replacement %.0f%%\n",
            format(round(.be_rep), big.mark = ",", scientific = FALSE), .be_rep / (P$nndss[1] * P$food[1] * P$dom[1]),
            100*mean(D$Cases > .be), 100*mean(D$Cases > .be_rep)))
cat(sprintf("Break-even burden: %s illnesses/yr (under-reporting multiplier %.2f)\n",
            format(round(.be), big.mark = ",", scientific = FALSE),
            .be / (P$nndss[1] * P$food[1] * P$dom[1])))
cat(sprintf("Estimated illnesses/yr: %s [%s, %s]\n",
            format(round(mean(D$Cases)), big.mark = ","),
            format(round(quantile(D$Cases, .025)), big.mark = ","),
            format(round(quantile(D$Cases, .975)), big.mark = ",")))
if (is.na(PPP_AUD_PER_USD)) cat("\nNOTE: PPP_AUD_PER_USD not set -- US$ equivalents and the\n",
                                "      Pichon-Riviere threshold conversion are not applied.\n", sep = "")
cat("Figures and CSV tables written to ./Rout/\n")
