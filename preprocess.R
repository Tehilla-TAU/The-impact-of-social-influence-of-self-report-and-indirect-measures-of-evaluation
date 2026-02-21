library(readr)
library(dplyr)

sessions <- read_csv("sessions.csv", show_col_types = FALSE)
allds    <- read_csv("allds.csv",    show_col_types = FALSE)
ratings  <- read_csv("ratings.csv",  show_col_types = FALSE)

included_ids <-
  sessions |>
  filter(finished == TRUE) |>
  select(session_id) |>
  distinct() |>
  inner_join(
    allds |>
      filter(exclude == 0) |>
      select(session_id) |>
      distinct(),
    by = "session_id"
  ) |>
  filter(session_id != 19506704) |>
  distinct()

analysis_df <-
  ratings |>
  semi_join(included_ids, by = "session_id") |>
  mutate(
    rating = as.numeric(rating),
    Exposure = as.numeric(Exposure),
    SocialRank = as.numeric(SocialRank),
    SocialInfluence = 6 - SocialRank
  ) |>
  transmute(session_id, Stimulus, Measure, rating, Exposure, SocialRank, SocialInfluence)

write_csv(analysis_df, "analysis_dataset_FINAL.csv")
