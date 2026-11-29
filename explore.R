library(tidyverse)

drugs <- read_csv(
  "https://raw.githubusercontent.com/rfordatascience/tidytuesday/main/data/2023/2023-03-14/drugs.csv"
)

human <- drugs |>
  filter(category == "human") |>
  mutate(auth_year = lubridate::year(marketing_authorisation_date))

human |> count(authorisation_status)

human |> count(orphan_medicine)

human |>
  summarise(
    n = n(),
    missing_year = sum(is.na(auth_year)),
    min_year = min(auth_year, na.rm = TRUE),
    max_year = max(auth_year, na.rm = TRUE)
  )

human |> count(orphan_medicine, generic)
human |> count(orphan_medicine, biosimilar)
human |> count(orphan_medicine, conditional_approval)
human |> count(orphan_medicine, exceptional_circumstances)
human |> count(orphan_medicine, accelerated_assessment)
human |> count(orphan_medicine, additional_monitoring)

human |>
  filter(is.na(auth_year)) |>
  count(authorisation_status, orphan_medicine)

model_data <- human |>
  filter(!is.na(auth_year)) |>
  select(orphan_medicine, auth_year, conditional_approval,
         exceptional_circumstances, accelerated_assessment,
         additional_monitoring) |>
  mutate(orphan = as.integer(orphan_medicine),
         year_c = auth_year - 2010)

nrow(model_data)
sum(model_data$orphan)

m0 <- glm(orphan ~ 1, data = model_data, family = binomial)
m1 <- glm(orphan ~ year_c, data = model_data, family = binomial)
m2 <- glm(orphan ~ year_c + I(year_c^2), data = model_data, family = binomial)
m3 <- glm(orphan ~ year_c + conditional_approval + exceptional_circumstances +
            accelerated_assessment, data = model_data, family = binomial)
m4 <- update(m3, . ~ . + additional_monitoring)

AIC(m0, m1, m2, m3, m4)
BIC(m0, m1, m2, m3, m4)
anova(m1, m2, m3, m4, test = "Chisq")
summary(m4)

m5 <- update(m4, . ~ . + I(year_c^2))

anova(m1, m2, test = "Chisq")
anova(m1, m3, test = "Chisq")
anova(m3, m4, test = "Chisq")
anova(m4, m5, test = "Chisq")
AIC(m4, m5); BIC(m4, m5)

library(pROC)
library(performance)
library(broom)

summary(m5)
tidy(m5, exponentiate = TRUE, conf.int = TRUE)

check_collinearity(m5)
auc(roc(model_data$orphan, fitted(m5)))

model_data |>
  mutate(p = fitted(m5), bin = ntile(p, 10)) |>
  group_by(bin) |>
  summarise(predicted = mean(p), observed = mean(orphan))

max(cooks.distance(m5))

newd <- expand_grid(
  year_c = seq(-15, 13, by = 1),
  conditional_approval = FALSE,
  exceptional_circumstances = FALSE,
  accelerated_assessment = FALSE,
  additional_monitoring = c(FALSE, TRUE)
)
newd$p <- predict(m5, newdata = newd, type = "response")
newd |> filter(year_c %in% c(-10, 0, 10)) 

newd$se <- predict(m5, newdata = newd, type = "link", se.fit = TRUE)$se.fit
newd$eta <- predict(m5, newdata = newd, type = "link")
newd <- newd |>
  mutate(year = 2010 + year_c,
         lo = plogis(eta - 1.96 * se),
         hi = plogis(eta + 1.96 * se),
         monitoring = if_else(additional_monitoring, "Additional monitoring", "No additional monitoring"))

newd |> filter(year %in% c(2000, 2010, 2020)) |> select(year, monitoring, p, lo, hi)

ggplot(newd, aes(year, p, colour = monitoring, fill = monitoring)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Authorization year", y = "Predicted probability of orphan designation",
       colour = NULL, fill = NULL,
       caption = "Pathway flags held at FALSE. Shaded bands show 95% confidence intervals.") +
  theme_minimal()