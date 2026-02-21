library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(lme4)
library(lmerTest)

# ---------- load main dataset (Self + EPT) ----------
df <-
  read_csv("analysis_dataset_FINAL.csv", show_col_types = FALSE) |>
  mutate(
    session_id = factor(session_id),
    Stimulus   = factor(Stimulus),
    Measure    = factor(Measure),
    rating = as.numeric(rating),
    Exposure = as.numeric(Exposure),
    SocialInfluence = as.numeric(SocialInfluence)
  )

#  run Base + RS + LRT, print key fixed effects ----------
run_two_models <- function(dat, label) {
  
  # ML fits for LRT comparison
  m_base_ml <- lmer(rating ~ Exposure + SocialInfluence + (1|session_id) + (1|Stimulus), dat, REML = FALSE)
  m_rs_ml   <- lmer(rating ~ Exposure + SocialInfluence + (Exposure + SocialInfluence | session_id) + (1|Stimulus), dat, REML = FALSE)
  
  cat("\n-- LRT (Base vs RS, ML) --\n")
  print(anova(m_base_ml, m_rs_ml))
  
  # REML fits for reporting
  m_base <- update(m_base_ml, REML = TRUE)
  m_rs   <- update(m_rs_ml,   REML = TRUE)
  
  cat("\n-- Base (REML): Exposure + SocialInfluence --\n")
  print(summary(m_base)$coefficients[c("Exposure","SocialInfluence"), , drop = FALSE])
  
  cat("\n-- RS (REML): Exposure + SocialInfluence --\n")
  print(summary(m_rs)$coefficients[c("Exposure","SocialInfluence"), , drop = FALSE])
  
  invisible(list(base = m_base, rs = m_rs))
}

# ============================================================
# 1) Sanity check: Self-report
# ============================================================
mods_self <- run_two_models(df |> filter(Measure == "Self-reported rating"), "Self-report")

# ============================================================
# 2) Focal test: EPT
# ============================================================
mods_ept  <- run_two_models(df |> filter(Measure == "EPT G score"), "EPT")

# ============================================================
# 3) Compare effect sizes between Self vs EPT (β + 95% CI)
# ============================================================
get_beta_ci <- function(mod, dv_label) {
  b <- summary(mod)$coefficients[c("Exposure","SocialInfluence"), , drop = FALSE] |>
    as.data.frame() |>
    tibble::rownames_to_column("Parameter") |>
    rename(Estimate = Estimate, SE = `Std. Error`, p = `Pr(>|t|)`)
  ci <- confint(mod, parm = c("Exposure","SocialInfluence"), method = "Wald") |>
    as.data.frame() |>
    tibble::rownames_to_column("Parameter") |>
    rename(CI_low = `2.5 %`, CI_high = `97.5 %`)
  left_join(b, ci, by = "Parameter") |> mutate(DV = dv_label)
}

cat("\n====================\n Compare Self vs EPT (β + 95% CI)\n====================\n")
# You choose which model to use for each DV (Base or RS). Here we print BOTH options.
cat("\n-- Using BASE models --\n")
print(bind_rows(
  get_beta_ci(mods_self$base, "Self-report (Base)"),
  get_beta_ci(mods_ept$base,  "EPT (Base)")
) |> arrange(Parameter, DV))

cat("\n-- Using RS models --\n")
print(bind_rows(
  get_beta_ci(mods_self$rs, "Self-report (RS)"),
  get_beta_ci(mods_ept$rs,  "EPT (RS)")
) |> arrange(Parameter, DV))

# ============================================================
# 4) Discounted Judgment (build long from allds; same inclusion rules)
# ============================================================
sessions <- read_csv("sessions.csv", show_col_types = FALSE)
allds    <- read_csv("allds.csv",    show_col_types = FALSE)

included_ids <-
  sessions |>
  filter(finished == TRUE) |>
  select(session_id) |>
  distinct() |>
  inner_join(
    allds |> filter(exclude == 0) |> select(session_id) |> distinct(),
    by = "session_id"
  ) |>
  filter(session_id != 19506704) |>
  distinct()

allds_included <- allds |> semi_join(included_ids, by = "session_id")

role_word_map <-
  allds_included |>
  select(session_id, target_liked, target_neutral, target_unliked,
         filler_liked, filler_neutral, filler_unliked) |>
  pivot_longer(-session_id, names_to = "role", values_to = "Stimulus") |>
  mutate(Exposure = if_else(str_starts(role, "target"), 1, 0) |> as.numeric())

role_socialrank_map <-
  allds_included |>
  select(session_id, any_of(names(allds_included) |> keep(\(x) str_detect(x, "^socialrank[\\._]")))) |>
  pivot_longer(-session_id, names_to = "sr_col", values_to = "SocialRank") |>
  mutate(
    role = sr_col |> str_replace("^socialrank\\.", "socialrank_") |> str_remove("^socialrank_"),
    SocialInfluence = 6 - as.numeric(SocialRank)
  ) |>
  select(session_id, role, SocialInfluence)

dj_long <-
  allds_included |>
  select(session_id, any_of(names(allds_included) |> keep(\(x) str_detect(x, "^countereval")))) |>
  pivot_longer(-session_id, names_to = "dj_var", values_to = "DJ_rating") |>
  mutate(
    role = dj_var |>
      str_replace("^countereval\\.social\\.", "") |>
      str_replace("^countereval_social_", "") |>
      str_replace("^countereval\\.exposure\\.", "") |>
      str_replace("^countereval_exposure_", ""),
    rating = as.numeric(DJ_rating)
  ) |>
  left_join(role_word_map, by = c("session_id", "role")) |>
  left_join(role_socialrank_map, by = c("session_id", "role")) |>
  transmute(
    session_id = factor(session_id),
    Stimulus = factor(Stimulus),
    rating,
    Exposure = as.numeric(Exposure),
    SocialInfluence = as.numeric(SocialInfluence)
  ) |>
  filter(!is.na(Stimulus), !is.na(rating))

mods_dj <- run_two_models(dj_long, "Discounted Judgment")

# ============================================================
# 5) Exploratory: Combined standardized model (Z within Measure)
# Standardized rating ~ (Exposure + SocialInfluence) * Measure + RI subject + RI stimulus
# Focus: Measure × SocialInfluence
# ============================================================
cat("\n====================\n Exploratory: Combined Z model\n====================\n")

df_z <-
  df |>
  group_by(Measure) |>
  mutate(Zrating = as.numeric(scale(rating))) |>
  ungroup()

m_combined <- lmer(
  Zrating ~ (Exposure + SocialInfluence) * Measure + (1|session_id) + (1|Stimulus),
  df_z,
  REML = TRUE
)

print(summary(m_combined)$coefficients[grep("SocialInfluence|Measure", rownames(summary(m_combined)$coefficients)), , drop = FALSE])

# ============================================================
# 6) Exploratory: Spearman correlations + paired-sample t-tests
# - Spearman: SocialInfluence vs DV (within each participant across 6 words)
# - Paired t-test: Exposure effect within each DV (mean exposed - mean new)
# ============================================================
exposure_diff <- function(dat) {
  dat |>
    group_by(session_id) |>
    summarise(diff = mean(rating[Exposure==1], na.rm=TRUE) - mean(rating[Exposure==0], na.rm=TRUE), .groups="drop")
}

spearman_rho <- function(dat) {
  dat |>
    group_by(session_id) |>
    summarise(rho = suppressWarnings(cor(SocialInfluence, rating, method="spearman")), .groups="drop")
}

cat("\n====================\n Exploratory: Paired t-tests (Exposure)\n====================\n")
print(t.test(exposure_diff(df |> filter(Measure=="Self-reported rating"))$diff, mu=0))
print(t.test(exposure_diff(df |> filter(Measure=="EPT G score"))$diff, mu=0))
print(t.test(exposure_diff(dj_long)$diff, mu=0))

cat("\n====================\n Exploratory: Spearman rho summaries (SocialInfluence~DV)\n====================\n")
print(summary(spearman_rho(df |> filter(Measure=="Self-reported rating"))$rho))
print(summary(spearman_rho(df |> filter(Measure=="EPT G score"))$rho))
print(summary(spearman_rho(dj_long)$rho))
