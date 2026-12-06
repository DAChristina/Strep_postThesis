rm(list = ls())
library(tidyverse)

if (!dir.exists("inputs")) {
  dir.create("inputs")
}

source("global/all_function_allAge.R")
# global/all_function_allAge.R also incorporated:
# burnin_days

# Data preparation for serotype 1
# mcstate data preparation #####################################################
# non-heterogeneity (allAges), weekly
serotype1_data <- read.csv("raw_data/serotype1_UKHSA_imperial_date_age_region_MOLIS_sequenced_postThesis_cleaned.csv") %>% 
  glimpse()

all_week <- data.frame(week_date = seq.Date(from = min(as.Date(serotype1_data$Earliest.specimen.date)),
                                            to = max(as.Date(serotype1_data$Earliest.specimen.date)), 
                                            by = 1)) %>% 
  dplyr::mutate(week_step = 1:nrow(.),
                iso_week = paste0(year(week_date), "-W", sprintf("%02d", week(week_date)), "-1"),
                yearWeek =ISOweek::ISOweek2date(iso_week)
                ) %>% 
  distinct(yearWeek) %>% 
  glimpse()


allAges_weekly_ser1 <- dplyr::left_join(
  all_week
  ,
  serotype1_data %>% 
    dplyr::mutate(Earliest.specimen.date = as.Date(Earliest.specimen.date),
                  iso_week = paste0(year(Earliest.specimen.date), "-W", sprintf("%02d", week(Earliest.specimen.date)), "-1"),
                  yearWeek =ISOweek::ISOweek2date(iso_week),
                  
                  ageGroup_s1 = case_when(
                    AGEYR < 15 ~ "0-14",
                    AGEYR >= 15 ~ "15+"
                  )
    ) %>% 
    dplyr::filter(!is.na(ageGroup_s1)) %>% 
    dplyr::group_by(yearWeek, ageGroup_s1) %>% 
    dplyr::summarise(count_serotype = n()) %>% 
    dplyr::ungroup() %>% 
    tidyr::pivot_wider(
      .,
      names_from = contains("ageGroup"),
      names_prefix = "count_",
      values_from = "count_serotype"
    ) %>% 
    dplyr::rename(
      count_s1_1 = "count_0-14",
      count_s1_2 = "count_15+"
    ) %>% 
    dplyr::arrange(yearWeek)
  ,
  by = "yearWeek"
  ) %>% 
  dplyr::mutate(
    yearWeek = as.Date(yearWeek),
    day = as.numeric(round((yearWeek - (as.Date("2003-01-01")-2)))), # min(dat_g$Earliest.specimen.date)-2 to make it 7
    
    # fill in NAs
    # count_s1_1 = ifelse(is.na(count_s1_1), 0, count_s1_1),
    # count_s1_2 = ifelse(is.na(count_s1_2), 0, count_s1_2),
    
    # adjust burn in
    day = burnin_days+day,
    count_s1_1 = ifelse(dplyr::row_number() == 1, NA, count_s1_1),
    count_s1_2 = ifelse(dplyr::row_number() == 1, NA, count_s1_2)
  ) %>% 
  dplyr::filter(day > 0,
                # adjust data fitting from the lowest case peak post-winter
                # yearWeek >= as.Date("2003-03-01")
                ) %>%
  glimpse()

# non-heterogeneity (allAges)
# 1. Age Group 2: weekly (every 7 days from 2010-01-04)
# Missing weeks represent zero counts in surveillance data
ageGroups1_2 <- allAges_weekly_ser1 %>%
  dplyr::filter(!is.na(count_s1_2)) %>% 
  dplyr::transmute(
    yearWeek = as.Date(yearWeek),
    weekAll = as.numeric((as.Date(yearWeek) - as.Date(min(all_week$yearWeek))) / 7),
    count_s1_2 = as.numeric(count_s1_2),
  ) %>%
  dplyr::arrange(yearWeek) %>%
  dplyr::distinct(yearWeek, .keep_all = TRUE) %>%
  dplyr::mutate(
    day = as.numeric(yearWeek - as.Date(min(all_week$yearWeek)))
  ) %>%
  dplyr::filter(day > 0) %>%
  glimpse()

# Build a complete regular weekly timeline (7-day steps) starting from day = 7
weekly_timeline <- data.frame(
  day = seq(from = 7, to = max(ageGroups1_2$day), by = 7)
) %>%
  dplyr::mutate(
    week_idx = dplyr::row_number(),
    # 4-week period index (28 days per period)
    period = (week_idx - 1) %/% 4 + 1
  )

# Merge Age Group 2 onto weekly timeline; missing weeks in weekly surveillance are true zeroes
ageGroups1_2_complete <- weekly_timeline %>%
  dplyr::left_join(ageGroups1_2, by = "day") %>%
  dplyr::mutate(
    yearWeek = as.Date(min(all_week$yearWeek)) + day,
    count_s1_2 = dplyr::coalesce(count_s1_2, 0)
  ) %>% 
  glimpse()

# 2. Age Group 1: 4-weekly / monthly accumulation
# Prepare Age Group 1 counts:
ageGroups1_1_weekly <-  allAges_weekly_ser1 %>%
  dplyr::filter(!is.na(count_s1_1)) %>% 
  dplyr::transmute(
    yearWeek = as.Date(yearWeek),
    count_s1_1 = as.numeric(count_s1_1),
  ) %>%
  dplyr::mutate(day = as.numeric(yearWeek - as.Date(min(all_week$yearWeek)))) %>%
  dplyr::filter(day > 0) %>% 
  glimpse()

ageGroups1_1_4weekly <- weekly_timeline %>%
  dplyr::left_join(ageGroups1_1_weekly, by = "day") %>%
  dplyr::mutate(
    count_s1_1 = dplyr::coalesce(count_s1_1, 0)
  ) %>%
  dplyr::group_by(period) %>%
  dplyr::summarise(
    day = max(day), # 4-week boundary (e.g. day 28, 56, 84...)
    count_s1_1 = sum(count_s1_1),
    .groups = "drop"
  ) %>% 
  glimpse()

# Align earlier_ne_df_1_monthly rows sequentially to 4-week boundaries (day 28, 56, 84...)
ageGroups1_1_prep <- allAges_weekly_ser1 %>%
  dplyr::filter(!is.na(count_s1_1)) %>% 
  dplyr::transmute(
    count_s1_1 = as.numeric(count_s1_1)
  )
n_periods <- min(nrow(ageGroups1_1_prep), max(weekly_timeline$period))
ageGroups1_1_4weekly <- data.frame(
  period = seq_len(n_periods),
  day = seq(from = 28, by = 28, length.out = n_periods),
  count_s1_1 = ageGroups1_1_prep$count_s1_1[seq_len(n_periods)]
) %>% 
  glimpse()

ageGroups1_combined <- ageGroups1_2_complete %>%
  dplyr::left_join(
    ageGroups1_1_4weekly %>% dplyr::select(day, count_s1_1),
    by = "day"
  ) %>%
  dplyr::mutate(
    yearMonth = as.Date(ifelse(!is.na(count_s1_1), yearWeek, NA))
  ) %>% 
  dplyr::arrange(day) %>%
  mcstate::particle_filter_data(
    time = "day",
    rate = 1,
    initial_time = 0
  ) %>%
  glimpse()

saveRDS(ageGroups1_combined, "raw_data/pmcmc_data_week_allAge_ser1_test_2agegroups.rds")

# test plot
ggplot(ageGroups1_combined
       , aes(x = yearWeek)) +
  geom_line(size = 0.5, aes(y = count_s1_1), colour = "darkgreen") +
  geom_line(size = 0.5, aes(y = count_s1_2), colour = "maroon") +
  geom_vline(xintercept = as.Date("2010-04-01"), color = "steelblue", linetype = "dashed") +
  scale_x_date(limits = c(as.Date("2002-12-31"), as.Date("2020-12-31")),
               date_breaks = "1 year",
               date_labels = "%Y") +
  # scale_y_log10() +
  theme_bw() +
  labs(
    title = "Serotype 1 Counts",
    y = "Serotype 1 counts"
  ) +
  theme(legend.position = c(0.15, 0.85),
        legend.title = element_blank(),
        legend.key.size = unit(0.8, "lines"),
        legend.text = element_text(size = 10),
        legend.background = element_rect(fill = "transparent", colour = "transparent"))










