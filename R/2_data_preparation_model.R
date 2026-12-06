rm(list = ls())
library(tidyverse)

if (!dir.exists("inputs")) {
  dir.create("inputs")
}

source("global/all_function_allAge.R")
# global/all_function_allAge.R also incorporated:
# burnin_days

# Data preparation for serotype 12F (GPSC55)
# mcstate data preparation #####################################################
# load epidata
dat_c <- read.csv("inputs/12F_Jan_2025_combined_cleaned.csv") %>% 
  dplyr::filter(ageGroup3 != "Unknown") %>% 
  dplyr::mutate(
    ageGroup12F = case_when(
      ageGroup6 == "45-64" | ageGroup6 == "65+" ~ "45+",
      TRUE ~ "0-44"
    )
  ) %>% 
  glimpse()

# load genomic data
gen <- read.csv("raw_data/genomic_data_cleaned.csv") %>% 
  dplyr::filter(!is.na(strain),
                collection_date >= as.Date("2017-08-01")) %>%  # after 2017-08-01
  glimpse()

earlier_ne_df_1 <- read.csv("raw_data/GPSC55_mlesky_cleaned_interpolated_predictedModel_binom_1.csv") %>% 
  glimpse()

earlier_ne_df_1_monthly <- read.csv("raw_data/GPSC55_mlesky_cleaned_interpolated_predictedModel_binom_1_monthly.csv") %>% 
  glimpse()

earlier_ne_df_2 <- read.csv("raw_data/GPSC55_mlesky_cleaned_interpolated_predictedModel_binom_2.csv") %>% 
  glimpse()

# load ne
# ne_55 <- read.csv("raw_data/GPSC55_mlesky_cleaned.csv") %>% 
#   dplyr::filter(date >= min(dat_c$week_date))
interpolated_ne <- read.csv("raw_data/GPSC55_mlesky_cleaned_interpolated.csv") %>% 
  dplyr::select(itr_Ne, yearWeek) %>% 
  dplyr::rename(Ne = itr_Ne) %>% 
  dplyr::mutate(yearWeek = as.Date(yearWeek)) %>% 
  glimpse()

# non-heterogeneity (allAges), weekly for 45+, 4-weekly (monthly) for 0-44
# 1. Age Group 2: weekly (every 7 days from 2010-01-04)
# Missing weeks represent zero counts in surveillance data
ageGroup12F_2 <- earlier_ne_df_2 %>%
  dplyr::transmute(
    yearWeek = as.Date(yearWeek),
    weekAll = as.numeric((as.Date(yearWeek) - as.Date("2001-01-01")) / 7),
    count_12F_2 = as.numeric(count_12F),
    count_55_2 = as.numeric(round(count_GPSC55))
  ) %>%
  dplyr::arrange(yearWeek) %>%
  dplyr::filter(yearWeek >= as.Date("2010-01-01")) %>%
  dplyr::distinct(yearWeek, .keep_all = TRUE) %>%
  dplyr::mutate(
    day = as.numeric(yearWeek - as.Date("2010-01-04"))
  ) %>%
  dplyr::filter(day > 0)

# Build a complete regular weekly timeline (7-day steps) starting from day = 7
weekly_timeline <- data.frame(
  day = seq(from = 7, to = max(ageGroup12F_2$day), by = 7)
) %>%
  dplyr::mutate(
    week_idx = dplyr::row_number(),
    # 4-week period index (28 days per period)
    period = (week_idx - 1) %/% 4 + 1
  )

# Merge Age Group 2 onto weekly timeline; missing weeks in weekly surveillance are true zeroes
ageGroup12F_2_complete <- weekly_timeline %>%
  dplyr::left_join(ageGroup12F_2, by = "day") %>%
  dplyr::mutate(
    yearWeek = as.Date("2010-01-04") + day,
    count_12F_2 = dplyr::coalesce(count_12F_2, 0),
    count_55_2 = dplyr::coalesce(count_55_2, 0)
  )

# 2. Age Group 1: 4-weekly / monthly accumulation
# Prepare Age Group 1 counts:
# If weekly counts earlier_ne_df_1 exist, aggregate them into 4-week blocks (treating missing weeks as 0)
# Otherwise, align earlier_ne_df_1_monthly sequentially to the 4-week boundary (day %% 28 == 0)
if (exists("earlier_ne_df_1") && "yearWeek" %in% names(earlier_ne_df_1)) {
  ageGroup12F_1_weekly <- earlier_ne_df_1 %>%
    dplyr::transmute(
      yearWeek = as.Date(yearWeek),
      count_12F_1 = as.numeric(count_12F),
      count_55_1 = as.numeric(round(count_GPSC55))
    ) %>%
    dplyr::filter(yearWeek >= as.Date("2010-01-01")) %>%
    dplyr::mutate(day = as.numeric(yearWeek - as.Date("2010-01-04"))) %>%
    dplyr::filter(day > 0)

  ageGroup12F_1_4weekly <- weekly_timeline %>%
    dplyr::left_join(ageGroup12F_1_weekly, by = "day") %>%
    dplyr::mutate(
      count_12F_1 = dplyr::coalesce(count_12F_1, 0),
      count_55_1 = dplyr::coalesce(count_55_1, 0)
    ) %>%
    dplyr::group_by(period) %>%
    dplyr::summarise(
      day = max(day), # 4-week boundary (e.g. day 28, 56, 84...)
      count_12F_1 = sum(count_12F_1),
      count_55_1 = sum(count_55_1),
      .groups = "drop"
    )
} else {
  # Align earlier_ne_df_1_monthly rows sequentially to 4-week boundaries (day 28, 56, 84...)
  ageGroup12F_1_prep <- earlier_ne_df_1_monthly %>%
    dplyr::transmute(
      count_12F_1 = as.numeric(count_12F),
      count_55_1 = as.numeric(round(count_GPSC55))
    )
  n_periods <- min(nrow(ageGroup12F_1_prep), max(weekly_timeline$period))
  ageGroup12F_1_4weekly <- data.frame(
    period = seq_len(n_periods),
    day = seq(from = 28, by = 28, length.out = n_periods),
    count_12F_1 = ageGroup12F_1_prep$count_12F_1[seq_len(n_periods)],
    count_55_1 = ageGroup12F_1_prep$count_55_1[seq_len(n_periods)]
  )
}

# 3. Combine both age groups onto the unified weekly timeline
# Age Group 2 is evaluated every week (missing weeks = 0).
# Age Group 1 is evaluated at 4-week boundaries (day %% 28 == 0), and NA on intermediate weeks.
ageGroup12F_combined <- ageGroup12F_2_complete %>%
  dplyr::left_join(
    ageGroup12F_1_4weekly %>% dplyr::select(day, count_12F_1, count_55_1),
    by = "day"
  ) %>%
  dplyr::mutate(
    yearMonth = as.Date(ifelse(!is.na(count_12F_1), yearWeek, NA))
  ) %>% 
  dplyr::arrange(day) %>%
  mcstate::particle_filter_data(
    time = "day",
    rate = 1,
    initial_time = 0
  ) %>%
  glimpse()

saveRDS(ageGroup12F_combined, "inputs/pmcmc_data_week_ageGroup12F.rds")

# test viz combined GPSC55
ageGroup12F_weekly <- ageGroup12F_combined

ageGroup12F_weekly_long <- ageGroup12F_weekly %>% 
  dplyr::mutate(
    count_12F_1 = coalesce(count_12F_1, 0),
    count_12F_2 = coalesce(count_12F_2, 0),
    count_55_1 = coalesce(count_55_1, 0),
    count_55_2 = coalesce(count_55_2, 0),
  ) %>% 
  tidyr::pivot_longer(cols = c(count_12F_1,
                               # count_12F_2,
                               count_55_1,
                               # count_55_2
                               # Ne
  ),
  names_to = "group",
  values_to = "count") %>% 
  glimpse()

# plot only 0-44
monthly_044 <- ggplot(ageGroup12F_combined %>% 
         dplyr::filter(!is.na(count_12F_1)) %>% 
         dplyr::mutate(
           count_12F_1 = coalesce(count_12F_1, 0),
           count_12F_2 = coalesce(count_12F_2, 0),
           count_55_1 = coalesce(count_55_1, 0),
           count_55_2 = coalesce(count_55_2, 0),
         ) %>% 
         tidyr::pivot_longer(cols = c(count_12F_1,
                                      # count_12F_2,
                                      count_55_1,
                                      # count_55_2
                                      # Ne
         ),
         names_to = "group",
         values_to = "count")
       , aes(x = yearWeek, y = count, colour = group)) +
  geom_line(size = 1) +
  scale_color_manual(values = c("count_12F_1" = "lightcoral",
                                "count_12F_2" = "maroon",
                                "count_55_1" = "grey40",
                                "count_55_2" = "grey10",
                                "Ne" = "gold2")) +
  geom_vline(xintercept = as.Date("2017-08-01"), color = "steelblue", linetype = "dashed") +
  scale_x_date(limits = c(as.Date("2010-01-01"), as.Date("2022-06-01")), 
               date_breaks = "1 year",
               date_labels = "%Y") +
  # scale_y_log10() +
  theme_bw() +
  labs(
    title = "Monthly Prediction + Real Data",
    y = "GPSC55 counts"
  ) +
  theme(legend.position = c(0.15, 0.85),
        legend.title = element_blank(),
        legend.key.size = unit(0.8, "lines"),
        legend.text = element_text(size = 10),
        legend.background = element_rect(fill = "transparent", colour = "transparent"))

# plot without Ne
weekly_044 <- ggplot(ageGroup12F_weekly_long %>% 
         dplyr::filter(group != "Ne")
       , aes(x = yearWeek, y = count, colour = group)) +
  geom_line(size = 1) +
  scale_color_manual(values = c("count_12F_1" = "lightcoral",
                                "count_12F_2" = "maroon",
                                "count_55_1" = "grey40",
                                "count_55_2" = "grey10",
                                "Ne" = "gold2")) +
  geom_vline(xintercept = as.Date("2017-08-01"), color = "steelblue", linetype = "dashed") +
  scale_x_date(limits = c(as.Date("2010-01-01"), as.Date("2022-06-01")), 
               date_breaks = "1 year",
               date_labels = "%Y") +
  # scale_y_log10() +
  theme_bw() +
  labs(
    title = "Weekly Prediction + Real Data",
    y = "GPSC55 counts"
  ) +
  theme(legend.position = c(0.15, 0.85),
        legend.title = element_blank(),
        legend.key.size = unit(0.8, "lines"),
        legend.text = element_text(size = 10),
        legend.background = element_rect(fill = "transparent", colour = "transparent"))

cowplot::plot_grid(monthly_044, weekly_044)

# test only available GPSC55 data for non-heterogeneity
gen <- read.csv("raw_data/genomic_data_cleaned.csv") %>% 
  dplyr::filter(!is.na(strain),
                # collection_date >= as.Date("2017-08-01")
  ) %>%  # after 2017-08-01
  glimpse()

edited_data <- dat_c %>% 
  dplyr::mutate(week_date = as.Date(week_date),
                iso_week = paste0(year(week_date), "-W", sprintf("%02d", week(week_date)), "-1"),
                yearWeek =ISOweek::ISOweek2date(iso_week)
  ) %>% 
  dplyr::group_by(yearWeek) %>% 
  dplyr::summarise(count_serotype = sum(counts)) %>% 
  dplyr::ungroup() %>% 
  dplyr::full_join(
    dplyr::bind_rows(
      gen %>% 
        dplyr::filter(strain == "GPSC55") %>% 
        dplyr::mutate(week_date = as.Date(week_date),
                      iso_week = paste0(year(week_date), "-W", sprintf("%02d", week(week_date)), "-1"),
                      yearWeek =ISOweek::ISOweek2date(iso_week)
        ) %>% 
        dplyr::group_by(yearWeek) %>% 
        dplyr::summarise(count_WGS_GPSC55 = n()) %>% 
        dplyr::ungroup() %>% 
        dplyr::mutate(yearWeek = as.Date(yearWeek))
      # ,
      # earlier_ne_df %>% 
      #   dplyr::select(yearWeek, predicted_count_GPSC55) %>% 
      #   dplyr::mutate(yearWeek = as.Date(yearWeek)) %>% 
      #   dplyr::filter(yearWeek <= as.Date("2017-08-01")) %>% 
      #   dplyr::rename(count_WGS_GPSC55 = predicted_count_GPSC55)
    )
    ,
    by = "yearWeek"
  ) %>% 
  dplyr::full_join(
    gen %>% 
      dplyr::filter(strain == "non55") %>% 
      dplyr::mutate(week_date = as.Date(week_date),
                    iso_week = paste0(year(week_date), "-W", sprintf("%02d", week(week_date)), "-1"),
                    yearWeek =ISOweek::ISOweek2date(iso_week)
      ) %>% 
      dplyr::group_by(yearWeek) %>% 
      dplyr::summarise(count_WGS_non55 = n()) %>% 
      dplyr::ungroup()
    ,
    by = "yearWeek"
  ) %>% 
  dplyr::full_join(
    interpolated_ne
    ,
    by = "yearWeek"
    ,
    relationship = "many-to-many"
  ) %>%
  dplyr::mutate(
    count_serotype = as.numeric(count_serotype),
    count_WGS_GPSC55 = as.numeric(count_WGS_GPSC55),
    count_WGS_non55 = as.numeric(count_WGS_non55),
    Ne = as.numeric(Ne)
  ) %>% 
  # tidyr::pivot_longer(
  #   cols = starts_with(c("count_")), # ignore Ne at the moment
  #   names_to = "type",
  #   values_to = "count"
  # ) %>% 
  dplyr::arrange(yearWeek) %>% 
  dplyr::filter(
    yearWeek >= as.Date("2010-01-01") # filter out data not based on initial Ne but the first time GPSC55 was predicted 
  ) %>%
  dplyr::mutate(# count_WGS_GPSC55 = round(count_WGS_GPSC55), # rounded cases
    # count_WGS_GPSC55 = ifelse(count_WGS_GPSC55 == 0, NA_real_, count_WGS_GPSC55),
    yearWeek = as.Date(yearWeek),
    day = as.numeric(round((yearWeek - as.Date("2010-01-04")))),
    # day = seq_len(n())
  ) %>%
  dplyr::filter(day > 0) %>% 
  mcstate::particle_filter_data(.,
                                time = "day", # I use steps instead of day
                                rate = 1, # I change the model to weekly, therefore weekly rate is required
                                initial_time = 0
  ) %>%
  glimpse()

saveRDS(edited_data, "inputs/pmcmc_data_week_allAge_nonGAM.rds")
