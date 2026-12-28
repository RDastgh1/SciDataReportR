# Run from the package root. All records and variable names are fictional.
set.seed(20270101)
n <- 300L
months <- c(0, 3, 6, 12, 18)
group <- sample(rep(1:3, each = n / 3))
site <- sample(rep(LETTERS[1:3], each = n / 3))
enrolled <- as.Date("2023-01-01") + sample(0:364, n, replace = TRUE)

# Last planned visit before permanent dropout. Single skipped visits are
# separate from withdrawal. Always observe baseline and the final attended visit.
last <- sample(2:5, n, replace = TRUE, prob = c(.04, .06, .10, .80))
id <- rep(seq_len(n), each = length(months))
visit <- rep(seq_along(months), times = n)
keep <- visit == 1 | visit == last[id] |
  (visit < last[id] & runif(length(id)) > .09)
id <- id[keep]
visit <- visit[keep]
nr <- length(id)
days <- round(months[visit] * 365.25 / 12) +
  ifelse(visit == 1, 0, sample(-18:18, nr, replace = TRUE))
df_Visits <- data.frame(
  ID = sprintf("SIM%03d", id),
  Group = paste("Group", LETTERS[group[id]]),
  Site = paste("Site", site[id]),
  Visit = months[visit],
  VisitDate = enrolled[id] + days,
  DaysSinceBaseline = days,
  Dropout = as.integer(visit == last[id] & visit < length(months))
)

# Shared participant effects give repeated observations within-person continuity.
# Higher burden is worse. A stays stable, B improves and C worsens on average.
# The personal slopes and irregular visit dates allow individual departures.
Noise <- function() rnorm(nr)
Latent <- function() .85 * rnorm(n)[id] + sqrt(1 - .85^2) * Noise()
g <- group[id]
shift <- c(-1, 0, 1)[g]
slope <- c(0, -1.4, 1.4)[group] + rnorm(n, sd = .45)
burden <- Latent() + slope[id] * days / 548
x <- Latent()
y <- Latent()
# A shared signal for paired variables, with opposite correlations in A and C.
rho <- c(.8, 0, -.8)[g]
z <- rho * x + sqrt(1 - rho^2) * Latent()

# Positive, negative, group-dependent and unrelated pairs across scales.
# Each variable has independent observation noise. Ordinal scores use cut points.
Binary <- function(signal) as.integer(signal + .6 * Noise() > 0)
Ordinal <- function(signal) findInterval(signal + .5 * Noise(), c(-1, 0, 1))
Score <- function(signal) round(50 + 10 * signal + 4 * Noise(), 1)
df_Visits$Symptom_A <- Binary(burden)
df_Visits$Symptom_B <- Binary(burden + .6 * shift)
df_Visits$Symptom_C <- Binary(-burden)
df_Visits$Symptom_D <- Binary(x)
df_Visits$Symptom_E <- Binary(z)
df_Visits$Symptom_F <- Binary(y)
df_Visits$Symptom_G <- Binary(Latent())
df_Visits$Symptom_H <- Binary(Latent())
df_Visits$Severity_A <- Ordinal(burden)
df_Visits$Severity_B <- Ordinal(burden + .4 * shift)
df_Visits$Severity_C <- Ordinal(-burden)
df_Visits$Severity_D <- Ordinal(x)
df_Visits$Severity_E <- Ordinal(z)
df_Visits$Severity_F <- Ordinal(Latent())

# Baseline effects range from large (A) to moderate (B) to absent (C).
df_Visits$Score_A <- Score(burden + shift)
df_Visits$Score_B <- Score(burden + .5 * shift)
df_Visits$Score_C <- Score(burden)
df_Visits$Score_D <- Score(x)
df_Visits$Score_E <- Score(z)
df_Visits$Score_F <- Score(Latent())
df_Visits$Measure_A <- Score(y)
df_Visits$Measure_B <- Score(y)
df_Visits$Measure_C <- Score(-y)
df_Visits$Measure_D <- Score(x)
df_Visits$Measure_E <- Score(z)
df_Visits$Measure_F <- Score(Latent())

# Sparse unusual measurements and item nonresponse at attended visits.
unusual <- sample(which(visit > 1), 8)
df_Visits$Measure_F[unusual] <- round(rnorm(8, 91, 2), 1)
vars_Items <- grep("^(Symptom|Severity|Score|Measure)_", names(df_Visits), value = TRUE)
for (variable in vars_Items) {
  missing_rate <- if (variable == "Measure_F") .15 else .035
  missing <- runif(nr) < missing_rate
  if (variable == "Measure_F") missing[unusual] <- FALSE
  df_Visits[[variable]][missing] <- NA
}

# Extend after the original draws so existing examples reproduce exactly.
# D/I/J and E/K/L follow x and z. F/M/N follow y. G and H remain independent.
# Different thresholds vary prevalence. Negative loadings reverse associations.
w <- Latent()
df_Additional <- data.frame(
  Symptom_I = Binary(x + .25),
  Symptom_J = Binary(-x + .15),
  Symptom_K = Binary(z - .25),
  Symptom_L = Binary(-z),
  Symptom_M = Binary(y + .35),
  Symptom_N = Binary(-y - .2),
  Symptom_O = Binary(w),
  Symptom_P = Binary(w - .25),
  Symptom_Q = Binary(-w + .3),
  Score_G = Score(w),
  Score_H = Score(-w)
)
for (variable in names(df_Additional)) {
  df_Additional[[variable]][runif(nr) < .035] <- NA
}
df_Visits <- cbind(df_Visits, df_Additional)
vars_Items <- c(paste0("Symptom_", LETTERS[1:17]), paste0("Severity_", LETTERS[1:6]),
                paste0("Score_", LETTERS[1:8]), paste0("Measure_", LETTERS[1:6]))
df_Visits <- df_Visits[c("ID", "Group", "Site", "Visit", "VisitDate",
                         "DaysSinceBaseline", "Dropout", vars_Items)]

# One codebook row per variable. Value labels are applied by RevalueData().
yes_no <- "0 = No; 1 = Yes"
df_Codebook <- data.frame(
  Variable = names(df_Visits),
  Label = c("Participant ID", "Study group", "Study site", "Scheduled visit",
            "Visit date", "Days since baseline", "Withdrew after this visit",
            sub("_", " ", vars_Items)),
  Category = c(rep("Participant", 3), rep("Follow-up", 4), rep("Symptoms", 17),
               rep("Severity", 6), rep("Scores", 8), rep("Measurements", 6)),
  Type = c("Character", "Categorical", "Categorical", "Ordinal", "Date", "Double",
           rep("Categorical", 18), rep("Ordinal", 6), rep("Double", 14)),
  Code = c(NA, NA, NA, "0 = Baseline; 3 = Month 3; 6 = Month 6; 12 = Month 12; 18 = Month 18",
           NA, NA, rep(yes_no, 18), rep("0 = None; 1 = Low; 2 = Moderate; 3 = High", 6),
           rep(NA_character_, 14)),
  MissingCode = NA_character_
)
df_Codebook$Recode <- ifelse(is.na(df_Codebook$Code), "No", "Yes")
df_Codebook$Notes <- NA_character_
df_Codebook$Notes[df_Codebook$Category == "Severity"] <- "Higher levels indicate greater severity."
df_Codebook$Notes[df_Codebook$Category == "Scores"] <- "Higher scores indicate greater burden."

SimulatedLongitudinalData <- df_Visits
SimulatedLongitudinalVariableTypes <- df_Codebook
usethis::use_data(SimulatedLongitudinalData, SimulatedLongitudinalVariableTypes, overwrite = TRUE)
