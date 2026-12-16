# Total population data by age, year for each region
# SOURCE: https://www.nomisweb.co.uk/

library(tidyverse)
library(socialmixr)
# Would be better to put consistency in the utilisation of contact matrix.
age.limits = c(0, 15)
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
# younger people (0-14) was 18% of the total population (socialmixr based on 2005)
# vaccinated children (0-2) to 0-14 age groups:
# contact_3_demographic <- suppressMessages(
#   socialmixr::contact_matrix(polymod,
#                              countries = "United Kingdom",
#                              age.limits = c(0, 3, 15),
#                              symmetric = TRUE
#   ))
# round(contact_3_demographic$demography$population[1]/contact_2_demographic$demography$population[1], 2)

# function for HPC run #########################################################
age_validation <- function(n_sts){
  dir_name <- paste0("outputs/genomics/trial_", n_sts, "/")
  dir.create(paste0(dir_name, "/figs"), FALSE, TRUE)
  
  # for serotype1
  age_groups_D1 <- c("<2", "2-4", "5-14")
  age_groups_D2 <- c("15-44", "45-64", "65+")
  age_groups_all <- c(age_groups_D1, age_groups_D2)
  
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
    dplyr::transmute(
      year,
      ageGroup6,
      model_group,
      PopProp
    )
  
  model_saved <- read.csv(
    paste0(dir_name, "incidence_modelled_serotype1.csv")
  ) %>%
    dplyr::mutate(
      yearWeek = as.Date(yearWeek),
      year = lubridate::year(yearWeek)
    ) %>% 
    glimpse()
  
  model_D1 <- model_saved %>%
    dplyr::filter(compartment == "model_D1") %>%
    dplyr::left_join(
      pop_proportions %>%
        dplyr::filter(model_group == "D1") %>% 
        dplyr::select(year, ageGroup6, PopProp)
      ,
      by = "year"
    ) %>%
    dplyr::filter(ageGroup6 %in% age_groups_D1) %>%
    dplyr::mutate(
      case_modelled = value * PopProp,
      window = "28-day"
    ) %>% 
    glimpse()
  
  model_D2 <- model_saved %>%
    dplyr::filter(compartment == "model_D2") %>%
    dplyr::left_join(
      pop_proportions %>%
        dplyr::filter(model_group == "D2") %>% 
        dplyr::select(year, ageGroup6, PopProp)
      ,
      by = "year"
    ) %>%
    dplyr::filter(ageGroup6 %in% age_groups_D2) %>%
    dplyr::mutate(
      case_modelled = value * PopProp,
      window = "weekly"
    ) %>% 
    glimpse()
  
  # load model result
  # (based on sir_stochastic_allAge_2post_pmcmc_picts.R, saved in outputs)
  incidence_modelled <- dplyr::bind_rows(
    model_D1,
    model_D2
  ) %>%
    dplyr::arrange(yearWeek, ageGroup6) %>% 
    glimpse()
  
  # D1 model dates are assumed to be 28-day period-end dates.
  d1_dates <- sort(unique(model_D1$yearWeek))
  d1_anchor <- min(d1_dates) - 28
  
  # comparison with the real case counts data
  serotype1_data <- read.csv("raw_data/serotype1_UKHSA_imperial_date_age_region_MOLIS_sequenced_postThesis_cleaned.csv") %>% 
    dplyr::mutate(
      Earliest.specimen.date = as.Date(Earliest.specimen.date),
      
      # convert date to ISO-week Monday
      iso_week = ISOweek::ISOweek(Earliest.specimen.date),
      yearWeek = ISOweek::ISOweek2date(
        paste0(iso_week, "-1")
      ),
      ageGroup6 = case_when(
        AGEYR < 2  ~ "<2",
        AGEYR < 5  ~ "2-4",
        AGEYR < 15 ~ "5-14",
        AGEYR < 45 ~ "15-44",
        AGEYR < 65 ~ "45-64",
        AGEYR >= 65 ~ "65+",
        TRUE ~ NA_character_
      )
    )  %>%
    dplyr::filter(!is.na(ageGroup6)) %>% 
    glimpse()
  
  observed_counts <- serotype1_data %>%
    dplyr::group_by(yearWeek, ageGroup6) %>%
    dplyr::summarise(
      case_data_s1 = dplyr::n(),
      .groups = "drop"
    )
  
  all_week <- data.frame(yearWeek = seq.Date(from = min(as.Date(serotype1_data$yearWeek)),
                                             to = max(as.Date(serotype1_data$yearWeek)), 
                                             by = "7 days")) %>% 
    distinct(yearWeek) %>% 
    glimpse()
  
  # include zero counts for every age group and week
  observed_weekly <- tidyr::crossing(
    yearWeek = all_week$yearWeek,
    ageGroup6 = age_groups_all
  ) %>%
    dplyr::left_join(
      observed_counts
      ,
      by = c("yearWeek", "ageGroup6")
    ) %>%
    dplyr::mutate(
      case_data_s1 = tidyr::replace_na(case_data_s1, 0),
      version = "data"
    )
  
  # serotype1_data_ageGroup6 <- dplyr::left_join(
  #   all_week
  #   ,
  #   serotype1_data %>% 
  #     dplyr::group_by(yearWeek, ageGroup6) %>% 
  #     dplyr::summarise(case_data_s1 = n()) %>% 
  #     dplyr::ungroup() %>% 
  #     tidyr::complete(yearWeek, ageGroup6,
  #                     fill = list(case_data_s1 = 0)) %>% 
  #     dplyr::mutate(
  #       case_data_s1 = as.numeric(case_data_s1),
  #       ageGroup6 = case_when(
  #         is.na(ageGroup6) ~ "Unknown",
  #         TRUE ~ ageGroup6
  #       )
  #     ) %>% 
  #     dplyr::arrange(yearWeek)
  #   ,
  #   by = "yearWeek"
  # ) %>% 
  #   dplyr::filter(ageGroup6 != "Unknown") %>% 
  #   glimpse()
  
  # D1 is aggregated into 28-day
  observed_D1 <- observed_weekly %>%
    dplyr::filter(ageGroup6 %in% age_groups_D1) %>%
    dplyr::mutate(
      period_end = d1_anchor +
        28 * ceiling(
          as.numeric(yearWeek - d1_anchor) / 28
        )
    ) %>%
    dplyr::filter(period_end %in% d1_dates) %>%
    dplyr::group_by(
      period_end,
      ageGroup6
    ) %>%
    dplyr::summarise(
      counts = sum(case_data_s1, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::rename(yearWeek = period_end) %>%
    dplyr::mutate(
      version = "data",
      window = "28-day"
    )
  
  # weekly observations
  observed_D2 <- observed_weekly %>%
    dplyr::filter(ageGroup6 %in% age_groups_D2) %>%
    dplyr::transmute(
      yearWeek,
      ageGroup6,
      version,
      counts = case_data_s1,
      window = "weekly"
    )
  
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
    observed_plot
  ) %>%
    dplyr::mutate(
      ageGroup6 = factor(
        ageGroup6,
        levels = c(
          "<2", "2-4", "5-14",
          "15-44", "45-64", "65+"
        )
      ),
      version = factor(
        version,
        levels = c("data", "model")
      )
    ) %>%
    dplyr::arrange(ageGroup6, version, yearWeek)
  
  # combine df
  png(paste0(dir_name, "figs/model_vs_data.png"),
      width = 24, height = 17, unit = "cm", res = 600)
  p <- ggplot(p_data,
              aes(x = yearWeek, y = counts,
                  color = version, group = version)) +
    geom_line(linewidth = 0.2) +
    geom_vline(aes(xintercept = as.Date("2010-04-01"),
                   colour = "PCV13 (April 2010)"),
               linetype = "dashed") +
    labs(
      title = "Serotype 1: model vs data"
    ) +
    facet_wrap(~ ageGroup6, 
               # scales = "free_y"
    ) +
    theme_bw()+
    theme(legend.position = "bottom")
  
  print(p)
  dev.off()
  
}

# a slight modification for college's HPC
args <- commandArgs(trailingOnly = T)
n_sts <- as.numeric(args[which(args == "--n_steps") + 1])

age_validation(n_sts)