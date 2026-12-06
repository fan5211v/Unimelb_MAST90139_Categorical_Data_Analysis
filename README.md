# Unimelb MAST90139 Categorical Data Analysis

## Acknowledgement

I would like to extend my sincere gratitude to the Unimelb MAST90139 2022S1 teaching team for providing the task description and data that this project builds on.

## Project Introduction

This project asks **how the structure of a categorical response decides which model to use**, through five classic data sets. It covers **binomial regression** with different link functions, logistic regression with an **ordered predictor**, **log-linear models** for contingency tables, **multinomial** and **proportional odds** models for several categories, and **generalised estimating equations (GEE)** for repeated measurements. It is implemented in R.

## Data

| File                  | Data                                                                 | Size                  | Source |
|-----------------------|----------------------------------------------------------------------|-----------------------|--------|
| `beetles.csv`         | Beetles killed by an insecticide at 8 dosages ($\log_{10}$ of the dose) | 481 beetles           | Bliss (1935), *Annals of Applied Biology* |
| `attitudes.csv`       | Attitudes to the role of women, by sex and years of education        | 2678 respondents      | General social surveys of 1974 and 1975, National Opinion Research Center |
| `death_penalty.csv`   | Death penalty by race of the defendant and of the victim             | 326 defendants        | Radelet (1981), *American Sociological Review* 46, 918-927 |
| `pneumoconiosis.csv`  | Severity of pneumoconiosis by years worked at the coal face          | 371 coal miners       | `pneumo` data of the R package `faraway` |
| `wheeze.csv`          | Wheeze at ages 7 to 10 and smoking of the mother                     | 537 children, 4 times | `ohio` data of the R package `geepack` |

The columns of `wheeze.csv` are the child (`id`), the age centred at 9 years (`age`), whether the mother smoked at the start of the study (`smoke`) and whether the child wheezed (`resp`).

## Project Tasks

### Task 1: Data Loading

Load the five CSV files.

### Task 2: Grouped Binary Response (Beetle Mortality)

- **Task 2.1:** Plot the empirical logits.
- **Task 2.2:** Fit a logistic regression.
- **Task 2.3:** Estimate the LD50, the odds ratio of a higher dosage and the probability of death, with confidence intervals.
- **Task 2.4:** Check the goodness of fit with the deviance and Pearson tests.
- **Task 2.5:** Add a quadratic term and compare the logit, probit and complementary log-log links.

![Dose-response curves](figures/beetles.png)

### Task 3: Ordered Predictor (Attitudes to the Role of Women)

- **Task 3.1:** Compare the observed proportions.
- **Task 3.2:** Test additivity with education as a nominal factor.
- **Task 3.3:** Use the order of the years of education and compare the models.
- **Task 3.4:** Interpret the chosen model with odds ratios.

![Proportions agreeing and fitted curves](figures/attitudes.png)

### Task 4: Contingency Table (Death Penalty in Florida)

- **Task 4.1:** Compare marginal and conditional proportions.
- **Task 4.2:** Test four independence hypotheses with log-linear models.
- **Task 4.3:** Test the same hypotheses with logistic regression where possible.
- **Task 4.4:** Check the result with an exact conditional test, since the table is small.

![Death penalty rates](figures/death_penalty.png)

### Task 5: Several Categories (Pneumoconiosis)

- **Task 5.1:** Arrange the data in long form.
- **Task 5.2:** Fit a multinomial logit model.
- **Task 5.3:** Fit a proportional odds model.
- **Task 5.4:** Check the proportional odds assumption and compare years with log(years).

![Observed proportions and fitted probabilities](figures/pneumoconiosis.png)

### Task 6: Repeated Binary Response (Wheeze in Children)

- **Task 6.1:** Examine the proportions and the correlation between ages.
- **Task 6.2:** Fit GEE with different working correlations and compare with ordinary logistic regression.
- **Task 6.3:** Estimate odds ratios.

![Observed proportions and GEE fit](figures/wheeze.png)

## Results

| Data           | Structure of the response         | Model                                    | Main Result |
|----------------|-----------------------------------|------------------------------------------|-------------|
| Beetles        | Grouped binary                    | Binomial GLM, complementary log-log link | LD50 of 1.778 |
| Attitudes      | Grouped binary, ordered predictor | Logistic regression, education * sex     | Odds ratio per year of education: 0.77 (men), 0.71 (women) |
| Death penalty  | Three-way contingency table       | Log-linear and logistic models           | Odds ratio of a white victim: 3.8 |
| Pneumoconiosis | Ordered categories                | Proportional odds model with log(years)  | Severe disease after 25 years: 0.098 |
| Wheeze         | Repeated binary                   | GEE, exchangeable correlation            | Odds ratio per year of age: 0.89 |

Goodness of fit of the three link functions for the beetles (6 degrees of freedom):

| Link                  | Deviance | p-value |  AIC  |  LD50  |
|-----------------------|:--------:|:-------:|:-----:|:------:|
| Logit                 |  13.63   |  0.034  | 43.83 | 1.771  |
| Probit                |  12.64   |  0.049  | 42.84 | 1.770  |
| Complementary log-log |   5.63   |  0.466  | 35.83 | 1.778  |

Proportion of defendants sentenced to death:

| Race of the Victim | Black Defendant | White Defendant |
|--------------------|:---------------:|:---------------:|
| Black              |  0.058 (6/103)  |    0 (0/9)      |
| White              |  0.175 (11/63)  | 0.126 (19/151)  |
| All cases          | 0.102 (17/166)  | 0.119 (19/160)  |

Effect of the mother's smoking on wheeze:

| Model                                      | Estimate | Standard Error | p-value |
|--------------------------------------------|:--------:|:--------------:|:-------:|
| Logistic regression (independence assumed) |  0.272   |     0.123      |  0.028  |
| GEE, exchangeable correlation              |  0.265   |     0.178      |  0.136  |

- **The shape of the link matters.** The logit model for the beetles is doubtful, while the complementary log-log link fits well with the same number of parameters.
- **Order adds power.** The interaction of education and sex is not detected with education as a factor (p = 0.175, 11 degrees of freedom), but is with education as a number (p = 0.028, 1 degree of freedom). BIC still prefers education alone.
- **Marginal tables can mislead (Simpson's paradox).** White defendants are sentenced to death slightly more often overall, but less often than black defendants for both races of the victim. Given the victim, the difference between defendants is not significant (exact p = 0.30), with only 36 death sentences in total.
- For pneumoconiosis, the proportional odds assumption is reasonable, and log(years) fits clearly better than years (AIC 414.6 against 422.9).
- **Ignoring repeated measurements changes the conclusion.** Treating the observations as independent makes the effect of smoking look significant, which GEE does not support.

Apart from the beetle experiment, the data are observational, so those results describe associations and not causes.

## Files Structure

- **`categorical_data_analysis.Rmd`**: Implementation, evaluation and analysis.
- **`data/`**
  - **`beetles.csv`**, **`attitudes.csv`**, **`death_penalty.csv`**, **`pneumoconiosis.csv`**, **`wheeze.csv`**: The five data sets.
- **`figures/`**: The figures shown in this README.

## Pipeline


1. Clone the repository.

```bash
git clone https://github.com/fan5211v/Unimelb_MAST90139_Categorical_Data_Analysis.git
cd Unimelb_MAST90139_Categorical_Data_Analysis
```

2. Install the required R packages.

```bash
Rscript -e 'install.packages(c("MASS", "nnet", "geepack", "rmarkdown"), repos = "https://cloud.r-project.org")'
```

3. Knit the R Markdown file in RStudio or using the command line.

```bash
Rscript -e 'rmarkdown::render("categorical_data_analysis.Rmd")'
```
