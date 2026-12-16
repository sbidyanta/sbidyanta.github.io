library(dplyr)
library(tidyr)
library(survival)
library(flextable)
library(officer)

df <- read.csv("~/nuclear_analysis.csv")

transitions <- tibble(
  trans = 1:3,
  from  = c(0, 1, 1),
  event = c("event_01", "event_10", "event_12"),
  label = c("0 → 1 (Pursuit)", "1 → 0 (Reversal)", "1 → 2 (Acquisition)")
)

labels <- c(
  ncap7                = "Nuclear Capability",
  gdppc                = "GDP per Capita",
  polity2              = "Democracy",
  nthreat              = "Nuclear Threat",
  c_threat             = "Conventional Threat",
  mids_ma              = "MID Involvement",
  nuclear_defender     = "Nuclear Defender",
  leadership_any       = "Leadership Change (Any)",
  leadership_regular   = "Leadership Change: Regular",
  leadership_irregular = "Leadership Change: Irregular",
  nuclear_n_cases      = "Sanctions",
  nuclear_max_duration = "Sanctions History"
)

base <- c("ncap7", "gdppc", "polity2", "nthreat", "c_threat", "mids_ma",
          "nuclear_defender", "leadership_any", "nuclear_n_cases", "nuclear_max_duration")
disaggregated <- unlist(lapply(base, function(v)
  if (v == "leadership_any") c("leadership_regular", "leadership_irregular") else v))

minus <- function(x) sub("-", "−", x, fixed = TRUE)

make_table <- function(covs, title) {
  msdat <- bind_rows(lapply(seq_len(nrow(transitions)), function(i) {
    t <- transitions[i, ]
    d <- df %>%
      filter(level == t$from) %>%
      transmute(ccode, trans = t$trans, tstart = gt - 1, tstop = gt,
                status = .data[[t$event]], across(all_of(covs), ~ replace_na(.x, 0)))
    for (j in transitions$trans) {
      for (v in covs) d[[paste0(v, "_", j)]] <- if (j == t$trans) d[[v]] else 0
    }
    select(d, -all_of(covs))
  }))

  terms <- unlist(lapply(transitions$trans, function(j) paste0(covs, "_", j)))
  model <- coxph(reformulate(c(terms, "strata(trans)", "cluster(ccode)"),
                             response = "Surv(tstart, tstop, status)"),
                 data = msdat, method = "breslow")
  cf <- summary(model)$coefficients

  coef_rows <- tibble(term = rownames(cf), est = cf[, "coef"],
                      se = cf[, "robust se"], p = cf[, "Pr(>|z|)"]) %>%
    mutate(
      var   = sub("_\\d$", "", term),
      col   = factor(transitions$label[as.integer(sub(".*_", "", term))], levels = transitions$label),
      stars = case_when(p < .001 ~ "***", p < .01 ~ "**", p < .05 ~ "*", p < .1 ~ "†", TRUE ~ ""),
      cell  = minus(sprintf("%.3f", est)),
      cell  = paste0(cell, " (", sprintf("%.3f", se), ")", stars)
    ) %>%
    arrange(match(var, covs)) %>%
    transmute(Variable = labels[var], col, cell) %>%
    pivot_wider(names_from = col, values_from = cell, names_expand = TRUE)

  fit_rows <- tibble(Variable = c("Observations", "Log likelihood"))
  for (j in transitions$trans) {
    d <- filter(msdat, trans == j)
    tj <- paste0(covs, "_", j)
    tj <- tj[vapply(d[tj], function(x) length(unique(x)) > 1, logical(1))]
    ll <- tryCatch(
      tail(coxph(reformulate(c(tj, "cluster(ccode)"), response = "Surv(tstop, status)"),
                 data = d, method = "breslow")$loglik, 1),
      error = function(e) NA_real_)
    fit_rows[[transitions$label[j]]] <- c(format(nrow(d), big.mark = ","), minus(sprintf("%.3f", ll)))
  }

  tab <- bind_rows(coef_rows, fit_rows)
  tab[is.na(tab)] <- ""
  flextable(tab) %>%
    set_caption(title) %>%
    align(j = 2:4, align = "center", part = "all") %>%
    autofit()
}

dir.create("output", showWarnings = FALSE)
doc <- read_docx() %>%
  body_add_flextable(make_table(base, "Table 1. Multi-State Survival Model Results")) %>%
  body_add_break() %>%
  body_add_flextable(make_table(disaggregated, "Table 2. Multi-State Survival Model Results with Disaggregated Leadership Change"))
print(doc, target = "~/reversal_tables.docx")
