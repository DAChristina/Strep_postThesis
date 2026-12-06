# Total population data by age, year for each region
# SOURCE: https://www.nomisweb.co.uk/

library(tidyverse)
library(socialmixr)
# Would be better to put consistency in the utilisation of contact matrix.
age.limits = c(0, 45)
N_age <- length(age.limits)

contact_2_demographic <- suppressMessages(
  socialmixr::contact_matrix(polymod,
                             countries = "United Kingdom",
                             age.limits = age.limits,
                             symmetric = TRUE
  ))

contact_2_demographic$demography
round(contact_2_demographic$demography$population[1]/sum(contact_2_demographic$demography$population), 2)
round(contact_2_demographic$demography$population[2]/sum(contact_2_demographic$demography$population), 2)

# function for HPC run #########################################################
age_validation <- function(n_sts){
  dir_name <- paste0("outputs/genomics/trial_", n_sts, "/")
  dir.create(paste0(dir_name, "/figs"), FALSE, TRUE)
  
  # for 12F
  age_groups_D1 <- c("<2", "2-4", "5-14", "15-44")
  age_groups_D2 <- c("45-64", "65+")
  
  pop_proportions <- read.csv("inputs/nomis_population_long.csv") %>%
    dplyr::group_by(ageGroup6, year) %>%
    dplyr::summarise(
      PopSize6 = sum(PopSize, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      model_group = dplyr::case_when(
        ageGroup6 %in% age_groups_D1 ~ "D1",
        ageGroup6 %in% age_groups_D2 ~ "D2",
        TRUE ~ NA_character_
      )
    ) %>%
    dplyr::filter(!is.na(model_group)) %>%
    dplyr::group_by(year, model_group) %>%
    dplyr::mutate(
      PopProp = PopSize6/sum(PopSize6)
    ) %>%
    dplyr::ungroup() %>%
    dplyr::select(year, ageGroup6, model_group, PopProp)
  
  model_saved <- read.csv(
    paste0(dir_name, "incidence_modelled_GPSC55.csv")
  ) %>%
    dplyr::mutate(
      yearWeek = as.Date(yearWeek),
      year = lubridate::year(yearWeek)
    )
  
  model_D1 <- model_saved %>%
    dplyr::filter(compartment == "model_D1") %>%
    dplyr::left_join(
      pop_proportions %>%
        dplyr::filter(model_group == "D1"),
      by = "year"
    ) %>%
    dplyr::filter(ageGroup6 %in% age_groups_D1) %>%
    dplyr::mutate(
      case_modelled = value * PopProp,
      window = "28-day"
    )
  
  model_D2 <- model_saved %>%
    dplyr::filter(compartment == "model_D2") %>%
    dplyr::left_join(
      pop_proportions %>%
        dplyr::filter(model_group == "D2"),
      by = "year"
    ) %>%
    dplyr::filter(ageGroup6 %in% age_groups_D2) %>%
    dplyr::mutate(
      case_modelled = value * PopProp,
      window = "weekly"
    )
  
  # load model result
  # (based on sir_stochastic_allAge_2post_pmcmc_picts.R, saved in outputs)
  incidence_modelled <- dplyr::bind_rows(
    model_D1,
    model_D2
  ) %>%
    dplyr::arrange(yearWeek, ageGroup6)
  
  # comparison with the real case counts data
  serotype12F_data <- read.csv("inputs/12F_Jan_2025_combined_cleaned.csv") %>% 
    glimpse()
  
  GPSC55_data <- read.csv("inputs/genomic_data_cleaned.csv") %>% 
    dplyr::mutate(week_date = as.Date(week_date),
                  iso_week = paste0(year(week_date), "-W", sprintf("%02d", week(week_date)), "-1"),
                  yearWeek =ISOweek::ISOweek2date(iso_week)
    ) %>% 
    glimpse()
  
  
  all_week <- data.frame(week_date = seq.Date(from = min(as.Date(serotype12F_data$week_date)),
                                              to = max(as.Date(serotype12F_data$week_date)), 
                                              by = 1)) %>% 
    dplyr::mutate(week_step = 1:nrow(.),
                  iso_week = paste0(year(week_date), "-W", sprintf("%02d", week(week_date)), "-1"),
                  yearWeek =ISOweek::ISOweek2date(iso_week)
    ) %>% 
    distinct(yearWeek) %>% 
    glimpse()
  
  # serotype 12F
  serotype12F_data_ageGroup6 <- dplyr::left_join(
    all_week
    ,
    serotype12F_data %>% 
      dplyr::filter(year >= 2010) %>% 
      dplyr::mutate(week_date = as.Date(week_date),
                    iso_week = paste0(year(week_date), "-W", sprintf("%02d", week(week_date)), "-1"),
                    yearWeek =ISOweek::ISOweek2date(iso_week)
      ) %>% 
      dplyr::group_by(yearWeek, ageGroup6) %>% 
      dplyr::summarise(case_data_12F = sum(counts)) %>% 
      dplyr::ungroup() %>% 
      tidyr::complete(yearWeek, ageGroup6,
                      fill = list(case_data_12F = 0)) %>% 
      dplyr::mutate(
        case_data_12F = as.numeric(case_data_12F),
        ageGroup6 = case_when(
          is.na(ageGroup6) ~ "Unknown",
          TRUE ~ ageGroup6
        )
      ) %>% 
      dplyr::arrange(yearWeek)
    ,
    by = "yearWeek"
  ) %>% 
    dplyr::filter(ageGroup6 != "Unknown") %>% 
    glimpse()
  
  # GPSC55
  GPSC55_data_ageGroup6 <- dplyr::left_join(
    all_week
    ,
    GPSC55_data %>% 
      dplyr::filter(strain == "GPSC55") %>% 
      dplyr::mutate(week_date = as.Date(week_date),
                    iso_week = paste0(year(week_date), "-W", sprintf("%02d", week(week_date)), "-1"),
                    yearWeek =ISOweek::ISOweek2date(iso_week)
      ) %>% 
      dplyr::group_by(yearWeek, ageGroup6) %>% 
      dplyr::summarise(case_data_GPSC55 = n()) %>% 
      dplyr::ungroup() %>% 
      tidyr::complete(yearWeek, ageGroup6,
                      fill = list(case_data_GPSC55 = 0)) %>% 
      dplyr::mutate(
        case_data_GPSC55 = as.numeric(case_data_GPSC55),
        ageGroup6 = case_when(
          is.na(ageGroup6) ~ "Unknown",
          TRUE ~ ageGroup6
        )
      ) %>% 
      dplyr::arrange(yearWeek)
    ,
    by = "yearWeek"
  ) %>% 
    dplyr::filter(ageGroup6 != "Unknown") %>% 
    glimpse()
  
  # Combine observed weekly datasets
  observed_weekly <- dplyr::bind_rows(
    serotype12F_data_ageGroup6 %>%
      dplyr::transmute(
        yearWeek = as.Date(yearWeek),
        ageGroup6,
        version = "data serotype12F",
        counts = case_data_12F
      ),
    GPSC55_data_ageGroup6 %>%
      dplyr::transmute(
        yearWeek = as.Date(yearWeek),
        ageGroup6,
        version = "data GPSC55",
        counts = case_data_GPSC55
      )
  )
  
  
  # D1 is aggregated into 28-day
  observed_D1 <- observed_weekly %>%
    dplyr::filter(ageGroup6 %in% age_groups_D1) %>%
    dplyr::filter(yearWeek > as.Date("2010-01-04")) %>%
    dplyr::mutate(
      period_end = as.Date("2010-01-04") +
        28 * ceiling(
          as.numeric(yearWeek - as.Date("2010-01-04")) / 28
        )
    ) %>%
    dplyr::group_by(
      period_end,
      ageGroup6,
      version
    ) %>%
    dplyr::summarise(
      counts = sum(counts, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::rename(yearWeek = period_end)
  
  # weekly observations
  observed_D2 <- observed_weekly %>%
    dplyr::filter(ageGroup6 %in% age_groups_D2)
  
  observed_plot <- dplyr::bind_rows(
    observed_D1,
    observed_D2
  )
  
  
  model_plot <- incidence_modelled %>%
    dplyr::transmute(
      yearWeek = as.Date(yearWeek),
      ageGroup6,
      version = "model",
      counts = case_modelled,
      window
    )
  
  p_data <- dplyr::bind_rows(
    model_plot,
    observed_plot %>%
      dplyr::mutate(
        window = dplyr::if_else(
          ageGroup6 %in% age_groups_D1,
          "28-day",
          "weekly"
        )
      )
  ) %>%
    dplyr::mutate(
      ageGroup6 = factor(
        ageGroup6,
        levels = c("<2", "2-4", "5-14", "15-44", "45-64", "65+")
      ),
      version = factor(
        version,
        levels = c(
          "data serotype12F",
          "data GPSC55",
          "model"
        )
      )
    ) %>% 
    dplyr::distinct(., .keep_all = T)
  
  png(paste0(dir_name, "figs/model_vs_data.png"),
      width = 24, height = 17, unit = "cm", res = 600)
  p <- ggplot(p_data,
              aes(x = yearWeek, y = counts,
                  color = version, group = version)) +
    geom_line(linewidth = 0.2) +
    # geom_vline(xintercept = as.Date("2017-09-01"), color = "steelblue",
    #            linetype = "dashed") +
    labs(
      title = "Serotype 12F & GPSC55: model vs data"
    ) +
    facet_wrap(~ ageGroup6, 
               # scales = "free_y"
    ) +
    theme_bw() +
    theme(legend.position = "bottom")
  
  print(p)
  dev.off()
  
}

# a slight modification for college's HPC
args <- commandArgs(trailingOnly = T)
n_sts <- as.numeric(args[which(args == "--n_steps") + 1])

age_validation(n_sts)
