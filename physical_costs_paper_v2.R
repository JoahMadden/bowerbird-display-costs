# Load the package
library(lme4)
library(lmerTest)
library(emmeans)
library(ggeffects)
library(ggplot2)
library(yarrr)
library(influence.ME)

library(glmmTMB)
library(DHARMa)

set.seed(123)


##### 1)	Do mean bower attendance rates relate to rainfall?

#load and clean data

data <- read.csv("C:/Users/jrm208/OneDrive - University of Exeter/Bowerbirds/Physical costs/across_yrs_physical_costs.csv")
data <- as.data.frame(data)

data$year <- as.factor(data$year)
data$bower_id <- as.factor(data$bower_id)


model1 <- lmer(rate_own_ab ~ year + (1|bower_id), data = data)
emmeans_results <- emmeans(model1, pairwise ~ year, adjust = "tukey")
emmeans_results$contrasts

# Plot residuals
plot(model1)

# Histogram of residuals
hist(residuals(model1))

# Q-Q plot
qqnorm(residuals(model1)); qqline(residuals(model1))

# Influence analysis by cluster (random effect = bower_id)
infl <- influence(model1, group = "bower_id")
plot(infl, which = "cook")

# Check parameter stability
dfb <- dfbetas(infl)

# Plot how estimates change when leaving out clusters
plot(dfb)

# View model summary
summary(model1)
VarCorr(model1)
confint(model1)
drop1(model1)




emm <- emmeans(model1, ~ year)
summary(emm)  # This prints mean and SE for each year

# Convert to data frame for ggplot
emm_df <- as.data.frame(emm)

#### FIgure 1


pirateplot(
  formula = rate_own_ab ~ year,
  data = data,
 # main = "Estimated mean of rate of owner attendance at bower",
  ylab = "Rate of owner attendance at bower \n(Hours/camera recording hours x1000)",
  xlab = "Year",
  avg.line.fun = mean,
  inf.method = "sd",
  theme = 2,  # Removes gridlines and background
  pal = "grey",
  point.col = "black",
  point.bg = "black",        # Background fill of points
  point.o = 0.4,             # Opacity (0 = transparent, 1 = solid)
  point.cex = 2,             # Size of points (default is 1)
  cex.names = 1.5,   # Font size for x-axis category labels
  cex.lab = 1.5,     # Font size for axis titles
  bar.f.col = "grey70"
)


###########  Month by month analysis

data <- read.csv("C:/Users/jrm208/OneDrive - University of Exeter/Bowerbirds/Physical costs/monthly_physical_costs.csv")
data <- as.data.frame(data)

data$year <- as.factor(data$year)
data$month <- as.factor(data$month)
data$log_tot_at_bower <- log(data$tot_at_bower + 1)
data$bower_id <- as.factor(data$bower_id)

model1 <- lmer(log_tot_at_bower ~ rainfall + prev_month_rain + two_prev_month_rain + (1 | month) + (1 | bower_id), data = data)

plot(model1)
hist((resid(model1) - mean(resid(model1))) / sd(resid(model1)), freq = FALSE); curve(dnorm, add = TRUE)
qqnorm(residuals(model1)); qqline(residuals(model1))

# Influence analysis by cluster (random effect = bower_id)
infl <- influence(model1, group = "bower_id")
plot(infl, which = "cook")

# Check parameter stability
dfb <- dfbetas(infl)

# Plot how estimates change when leaving out clusters
plot(dfb)

# View model summary
summary(model1)
VarCorr(model1)
confint(model1)
drop1(model1)


# Get predicted effects for each variable
pred_rainfall <- ggpredict(model1, terms = "rainfall")
pred_prev <- ggpredict(model1, terms = "prev_month_rain")
pred_two_prev <- ggpredict(model1, terms = "two_prev_month_rain")

# Add a column to label the variable
pred_rainfall$predictor <- "Rainfall that month"
pred_prev$predictor <- "Previous month's rainfall"
pred_two_prev$predictor <- "Rainfall from two months ago"

# Combine into one data frame
all_preds <- rbind(pred_rainfall, pred_prev, pred_two_prev)

###### Figure 2


# Plot
ggplot(all_preds, aes(x = x, y = predicted, color = predictor, fill = predictor, linetype = predictor)) +
  geom_line(size = 1.2) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, color = NA) +
  scale_color_manual(values = c(
    "Rainfall that month" = "black", 
    "Previous month's rainfall" = "grey", 
    "Rainfall from two months ago" = "lightgrey"
  )) +
  scale_fill_manual(values = c(
    "Rainfall that month" = "black", 
    "Previous month's rainfall" = "grey", 
    "Rainfall from two months ago" = "lightgrey"
  )) +
  scale_linetype_manual(values = c(
    "Rainfall that month" = "solid", 
    "Previous month's rainfall" = "solid",
    "Rainfall from two months ago" = "dotted"
  )) +
  labs(
    x = "Monthly rainfall (mm)",
    y = "Predicted log(Time at Bower)",
    title = ""
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    legend.title = element_blank()
  )



######  2)	Do naturally higher local food supplies increase individual bower attendance rates?

data <- read.csv("C:/Users/jrm208/OneDrive - University of Exeter/Bowerbirds/Physical costs/across_yrs_physical_costs.csv")
data <- as.data.frame(data)

data$year <- as.factor(data$year)
data$bower_id <- as.factor(data$bower_id)

#rounding deco count data for us with poisson dist models
data$tot_all_decos <- round(data$tot_all_decos)
data$tot_perish_decos <- round(data$tot_perish_decos)

### Subset so just 2011 when transects were conducted

data_2011 <- data[data$year == 2011, ]

model1 <- lm(rate_own_ab ~ tot_edible_plants_trans, data = data_2011)

plot(model1)
hist((resid(model1) - mean(resid(model1))) / sd(resid(model1)), freq = FALSE); curve(dnorm, add = TRUE)
qqnorm(residuals(model1)); qqline(residuals(model1))


model1 <- glm(tot_all_decos ~ tot_edible_plants_trans, 
              data = data_2011,
              family = quasipoisson) #originally tried poisson distribution but high level of overdispersion

model1 <- glm(tot_perish_decos ~ tot_edible_plants_trans, 
              data = data_2011,
              family = quasipoisson)

plot(model1)
hist((resid(model1) - mean(resid(model1))) / sd(resid(model1)), freq = FALSE); curve(dnorm, add = TRUE)
qqnorm(residuals(model1)); qqline(residuals(model1))

# View model summary
summary(model1)
confint(model1)



## Figure 3
ggplot(data, aes(x = tot_edible_plants_trans, y = tot_all_decos)) +
  geom_point(color = "darkgrey", alpha = 0.7, size = 2) +  # raw data points
  geom_smooth(method = "lm", se = TRUE, color = "black", fill = "lightgrey") +  # regression line with 95% CI
  labs(
    x = "Total edible plants on the transect around the bower",
    y = "Number of decorations on the bower",
    title = ""
  ) +
  theme(
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white", color = NA), 
    axis.line = element_line(color = "black"),
    legend.title = element_text(size = 14),
    plot.title = element_text(size = 18, face = "bold"),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14)
  )



######  3)	Does increased bower attendance influence bower properties?

data$log_tot_perish_decos <- log(data$tot_perish_decos)
data$log_tot_all_decos <- log(data$tot_all_decos)

## Using an LMM approach on log transformed number of perishable decorations - neg binomial models won't converge

## Perishable decorations

model1 <- lmer(log_tot_perish_decos ~ rate_own_ab  + year + (1 | bower_id),
                data = data)

plot(model1)
hist((resid(model1) - mean(resid(model1))) / sd(resid(model1)), freq = FALSE); curve(dnorm, add = TRUE)
qqnorm(residuals(model1)); qqline(residuals(model1))

# View model summary
summary(model1)
confint(model1)


# Get predicted values for rate_own_ab (controlling for year)
preds <- ggpredict(model1, terms = "rate_own_ab")

ggplot(preds, aes(x = x, y = predicted)) +
  geom_line(color = "black", size = 1.2) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), fill = "grey", alpha = 0.2) +
  labs(
    x = "Time that owner spent at bower",
    y = "Predicted total number of perishable decorations"
  ) +
  scale_y_continuous(limits = c(0, NA)) +  # Ensures y-axis starts at 0
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    legend.title = element_text(size = 14),
    plot.title = element_text(size = 18, face = "bold"),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14)
  )

##Total decorations

model1 <- lmer(log_tot_all_decos ~ rate_own_ab  + year + (1 | bower_id),
               data = data)

plot(model1)
hist((resid(model1) - mean(resid(model1))) / sd(resid(model1)), freq = FALSE); curve(dnorm, add = TRUE)
qqnorm(residuals(model1)); qqline(residuals(model1))

# View model summary
summary(model1)
confint(model1)
VarCorr(model1)

## Other bower measures with NS results

model1 <- lmer(av_length ~ rate_own_ab + year + (1 | bower_id), data = data)

model1 <- lmer(av_height ~ rate_own_ab + year + (1 | bower_id), data = data)

model1 <- lmer(av_thickness ~ rate_own_ab + year + (1 | bower_id), data = data)

plot(model1)
hist((resid(model1) - mean(resid(model1))) / sd(resid(model1)), freq = FALSE); curve(dnorm, add = TRUE)
qqnorm(residuals(model1)); qqline(residuals(model1))

# View model summary
summary(model1)
confint(model1)
VarCorr(model1)








## Perishable decorations

model1<-glmmTMB(tot_perish_decos ~ rate_own_ab  + year + (1 | bower_id), 
                ziformula = ~0,  # if zero-inflated, set as ziformual = ., otherwise set to 0 
                family = nbinom2(link = "log"),
                data = data)
               

# View model summary
summary(model1)
anova(model1)
confint(model1)
VarCorr(model1)

# test for zero-inflation using DHARMa
simulationOutput <- simulateResiduals(fittedModel = model1)

# the plot function runs 4 tests
# i) KS test ii) Dispersion test iii) Outlier test iv) quantile test
plot(simulationOutput, quantreg = TRUE)

# testing zero inflation
testZeroInflation(simulationOutput)

# Dispersion test - for details see ?testDispersion
testDispersion(simulationOutput) # tests under and overdispersion



# Get predicted values for rate_own_ab (controlling for year)
preds <- ggpredict(model1, terms = "rate_own_ab")

ggplot(preds, aes(x = x, y = predicted)) +
  geom_line(color = "black", size = 1.2) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), fill = "grey", alpha = 0.2) +
  labs(
    x = "Time that owner spent at bower",
    y = "Predicted total number of perishable decorations"
  ) +
  scale_y_continuous(limits = c(0, NA)) +  # Ensures y-axis starts at 0
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    legend.title = element_text(size = 14),
    plot.title = element_text(size = 18, face = "bold"),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14)
  )

## All decorations

model1<-glmmTMB(tot_all_decos ~ rate_own_ab  + year + (year | bower_id), 
                ziformula = ~0,  # if zero-inflated, set as ziformual = ., otherwise set to 0 
                family = nbinom2(link = "log"),
                data = data)

# View model summary
summary(model1)
anova(model1)
confint(model1)
VarCorr(model1)

# test for zero-inflation using DHARMa
simulationOutput <- simulateResiduals(fittedModel = model1)

# the plot function runs 4 tests
# i) KS test ii) Dispersion test iii) Outlier test iv) quantile test
plot(simulationOutput, quantreg = TRUE)

# testing zero inflation
testZeroInflation(simulationOutput)

# Dispersion test - for details see ?testDispersion
testDispersion(simulationOutput) # tests under and overdispersion



# Get predicted values for rate_own_ab (controlling for year)
preds <- ggpredict(model1, terms = "rate_own_ab")

ggplot(preds, aes(x = x, y = predicted)) +
  geom_line(color = "black", size = 1.2) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), fill = "grey", alpha = 0.2) +
  labs(
    x = "Time that owner spent at bower",
    y = "Predicted total number of decorations"
  ) +
  scale_y_continuous(limits = c(0, NA)) +  # Ensures y-axis starts at 0
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    legend.title = element_text(size = 14),
    plot.title = element_text(size = 18, face = "bold"),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14)
  )




## Other bower measures with NS results

model1 <- lmer(av_length ~ rate_own_ab + year + (1 | bower_id), data = data)

model1 <- lmer(av_height ~ rate_own_ab + year + (1 | bower_id), data = data)

model1 <- lmer(av_thickness ~ rate_own_ab + year + (1 | bower_id), data = data)

# Plot residuals
plot(model1)

# Q-Q plot
qqnorm(residuals(model1)); qqline(residuals(model1))

summary(model1)

### ### 4)	Does artificially provisioning males increase bower attendance behaviours?

data <- read.csv("C:/Users/jrm208/OneDrive - University of Exeter/Bowerbirds/Physical costs/expt_behav_physical_costs.csv")
data <- as.data.frame(data)

# Make sure fed_unfed is a factor
data$fed_unfed <- as.factor(data$fed_unfed)

# Perform Mann–Whitney U test
wilcox.test(percent_time_ab ~ fed_unfed, data = data)


#### Figure 5

levels(data$fed_unfed)[levels(data$fed_unfed) == "fed"] <- "Provisioned"
levels(data$fed_unfed)[levels(data$fed_unfed) == "unfed"] <- "Not Provisioned"

pirateplot(
  formula = percent_time_ab ~ fed_unfed,
  data = data,
  # main = "Estimated mean of rate of owner attendance at bower",
  xlab = "Feeding Condition",
  ylab = "Mean time at bower \n(hours/camera recording hours x 1000)",
  avg.line.fun = median,
  inf.method = "iqr",
  #quant = c(.1, .9), quant.lwd = 1, quant.col = "black",
  theme = 2,  # Removes gridlines and background
  pal = "grey",
  point.col = "black",
  point.bg = "black",        # Background fill of points
  point.o = 0.4,             # Opacity (0 = transparent, 1 = solid)
  point.cex = 2,             # Size of points (default is 1)
  cex.names = 1.5,   # Font size for x-axis category labels
  cex.lab = 1.5,     # Font size for axis titles
  bar.f.col = "grey70"
)



############  5)	Does artificially provisioning males improve bower quality?

data <- read.csv("C:/Users/jrm208/OneDrive - University of Exeter/Bowerbirds/Physical costs/expt_measures_physical_costs.csv")
data <- as.data.frame(data)

# Make sure fed_unfed and pre_post are factors
data$fed_unfed <- as.factor(data$fed_unfed)
data$pre_post <- as.factor(data$pre_post)

model1<-glmmTMB(tot_decos ~ fed_unfed * pre_post  + (1 | bower_id), 
                ziformula = ~0,  # if zero-inflated, set as ziformual = ., otherwise set to 0 
                family = nbinom2(link = "log"),
                data = data,
                control = glmmTMBControl(optimizer = optim, optArgs = list(method = "L-BFGS-B")))

# test for zero-inflation using DHARMa
simulationOutput <- simulateResiduals(fittedModel = model1)

# the plot function runs 4 tests
# i) KS test ii) Dispersion test iii) Outlier test iv) quantile test
plot(simulationOutput, quantreg = TRUE)

# View model summary
summary(model1)
drop1(model1)
VarCorr(model1)
confint(model1)


emm <- emmeans(model1, ~ fed_unfed * pre_post)

# Convert to data frame for plotting
emm_df <- as.data.frame(emm)

# Ensure correct order of pre_post levels
emm_df$pre_post <- factor(emm_df$pre_post, levels = c("pre", "post"))


#### Figure 6
data$pre_post <- factor(data$pre_post, levels = c("pre", "post"))
levels(data$fed_unfed)[levels(data$fed_unfed) == "fed"] <- "Provisioned"
levels(data$fed_unfed)[levels(data$fed_unfed) == "unfed"] <- "Not Provisioned"

pirateplot(
  formula = tot_decos ~ pre_post + fed_unfed,
  data = data,
  xlab = "Feeding Condition",
  ylab = "Number of Decorations (Log)",
  avg.line.fun = mean,
  inf.method = "ci",
  theme = 2,  
  pal = "grey",
  point.col = "black",
  point.bg = "black",        # Background fill of points
  point.o = 0.4,             # Opacity (0 = transparent, 1 = solid)
  point.cex = 2,             # Size of points (default is 1)
  cex.names = 1.5,   # Font size for x-axis category labels
  cex.lab = 1.5,     # Font size for axis titles
  bar.f.col = "grey70"
)





#### Avenue measures

model1 <- lmer(av_length ~ fed_unfed * pre_post + (1 | bower_id), data = data)

plot(model1)
hist((resid(model1) - mean(resid(model1))) / sd(resid(model1)), freq = FALSE); curve(dnorm, add = TRUE)
qqnorm(residuals(model1)); qqline(residuals(model1))

# View model summary
summary(model1)
confint(model1)
VarCorr(model1)

model1 <- lmer(av_height ~ fed_unfed * pre_post + (1 | bower_id), data = data)

plot(model1)
hist((resid(model1) - mean(resid(model1))) / sd(resid(model1)), freq = FALSE); curve(dnorm, add = TRUE)
qqnorm(residuals(model1)); qqline(residuals(model1))

# View model summary
summary(model1)
confint(model1)
VarCorr(model1)


model1 <- lmer(av_visibility ~ fed_unfed * pre_post + (1 | bower_id), data = data)

plot(model1)
hist((resid(model1) - mean(resid(model1))) / sd(resid(model1)), freq = FALSE); curve(dnorm, add = TRUE)
qqnorm(residuals(model1)); qqline(residuals(model1))

# View model summary
summary(model1)
confint(model1)
VarCorr(model1)

