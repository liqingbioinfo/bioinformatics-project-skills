library(metafor)
library(dplyr)
library(knitr)


# Function to perform meta-analysis and return results as a data frame
run_meta_analysis <- function(HR, CI_lower, CI_upper, set_name) {
  logHR <- log(HR)
  SE <- (log(CI_upper) - log(CI_lower)) / 3.92
  res <- rma(yi = logHR, sei = SE, method = "DL")
  
  results_df <- data.frame(
    Set = set_name,
    Pooled_HR = round(exp(res$b), 2),
    CI = paste(round(exp(res$ci.lb), 2), "-", round(exp(res$ci.ub), 2)),
    P_value = format.pval(res$pval, digits = 3),
    Cochran_Q = round(res$QE, 2),
    Q_P_value = format.pval(res$QEp, digits = 3),
    I2 = round(res$I2, 1)
  )
  return(results_df)
}

#etable1

# Data sets for each demographic variable across time periods
data_sets <- list(
  # Sex: Male (reference: Female)
  list(
    HR = c(1.1, 1.06, 1.01),
    CI_lower = c(1.06, 0.99, 0.91),
    CI_upper = c(1.14, 1.12, 1.13),
    name = "Sex: Male"
  ),
  # Ethnicity: Asian or Pacific Islander (reference: Non-Hispanic White)
  list(
    HR = c(0.8, 1.4, 1.45),
    CI_lower = c(0.67, 1.08, 0.93),
    CI_upper = c(0.96, 1.81, 2.26),
    name = "Ethnicity: Asian or Pacific Islander"
  ),
  # Ethnicity: Hispanic (reference: Non-Hispanic White)
  list(
    HR = c(0.89, 1.1, 0.97),
    CI_lower = c(0.70, 0.74, 0.39),
    CI_upper = c(1.14, 1.62, 2.40),
    name = "Ethnicity: Hispanic"
  ),
  # Ethnicity: Non-Hispanic Black (reference: Non-Hispanic White)
  list(
    HR = c(0.89, 0.95, 1.26),
    CI_lower = c(0.83, 0.85, 1.06),
    CI_upper = c(0.96, 1.06, 1.50),
    name = "Ethnicity: Non-Hispanic Black"
  ),
  # Obesity (reference: Non-obese)
  list(
    HR = c(1.18, 0.96, 1.03),
    CI_lower = c(1.13, 0.90, 0.92),
    CI_upper = c(1.23, 1.02, 1.16),
    name = "Obesity"
  ),
  # Polyp Onset Age: 0-49 (reference: ≥50)
  list(
    HR = c(1.17, 0.67, 0.93),
    CI_lower = c(1.11, 0.61, 0.81),
    CI_upper = c(1.23, 0.73, 1.06),
    name = "Polyp Onset Age: 0-49"
  ),
  # Family History of Polyps (reference: No)
  list(
    HR = c(1.04, 1.33, 1.01),
    CI_lower = c(0.93, 1.12, 0.74),
    CI_upper = c(1.17, 1.58, 1.38),
    name = "Family History of Polyps"
  ),
  # Family History of Colorectal Cancer (reference: No)
  list(
    HR = c(1.24, 1.15, 1.09),
    CI_lower = c(1.18, 1.06, 0.94),
    CI_upper = c(1.31, 1.25, 1.26),
    name = "Family History of Colorectal Cancer"
  )
)

# Run meta-analysis for each set and combine results
results_list <- lapply(data_sets, function(set) {
  run_meta_analysis(set$HR, set$CI_lower, set$CI_upper, set$name)
})
combined_results <- bind_rows(results_list)

# Create a formatted table with kable
kable_table <- kable(
  combined_results,
  col.names = c("Set", "Pooled HR", "95% CI", "P-value", "Cochran's Q", "Q P-value", "I² (%)"),
  caption = "eTable 1: Meta-Analysis Results by Demographic Variables Across Time Periods",
  format = "markdown"
)

# Display the table
print(kable_table)



-------
#etable 2
  
library(metafor)
library(dplyr)
library(knitr)

# Function to format p-value in the desired scientific notation (e.g., 1.2 × 10⁻¹⁵⁰)
format_pval_custom <- function(pval) {
  if (pval == 0) {
    return("< 2.22 × 10⁻³⁰⁸")  # R's machine precision limit for doubles
  }
  # Convert p-value to scientific notation
  sci_notation <- format(pval, scientific = TRUE)
  # Split into coefficient and exponent
  parts <- unlist(strsplit(sci_notation, "e"))
  coef <- as.numeric(parts[1])
  exp <- as.numeric(parts[2])
  # Round coefficient to 2 decimal places
  coef <- round(coef, 2)
  # Format as "coef × 10^exp"
  formatted <- paste0(coef, " × 10⁻", abs(exp))
  return(formatted)
}

# Function to perform meta-analysis and return results as a data frame
run_meta_analysis <- function(HR, CI_lower, CI_upper, set_name) {
  logHR <- log(HR)
  SE <- (log(CI_upper) - log(CI_lower)) / 3.92
  res <- rma(yi = logHR, sei = SE, method = "DL")
  
  results_df <- data.frame(
    Set = set_name,
    Pooled_HR = round(exp(res$b), 2),
    CI = paste(round(exp(res$ci.lb), 2), "-", round(exp(res$ci.ub), 2)),
    P_value = format_pval_custom(res$pval),
    Cochran_Q = round(res$QE, 2),
    Q_P_value = format_pval_custom(res$QEp),
    I2 = round(res$I2, 1)
  )
  return(results_df)
}

# Data sets for each polyp characteristic across time periods
data_sets <- list(
  # Polyp Types: Villous (reference: Tubular)
  list(
    HR = c(2.55, 0.9, 2.36),
    CI_lower = c(2.31, 0.77, 1.89),
    CI_upper = c(2.81, 1.04, 2.94),
    name = "Polyp Type: Villous"
  ),
  # Polyp Types: Tubulovillous (reference: Tubular)
  list(
    HR = c(2.18, 0.55, 0.75),
    CI_lower = c(1.99, 0.46, 0.54),
    CI_upper = c(2.39, 0.66, 1.05),
    name = "Polyp Type: Tubulovillous"
  ),
  # Polyp Types: Serrated (reference: Tubular)
  list(
    HR = c(1.3, 0.9, 0.99),
    CI_lower = c(1.18, 0.79, 0.73),
    CI_upper = c(1.44, 1.03, 1.34),
    name = "Polyp Type: Serrated"
  ),
  # Polyp Types: Not defined (reference: Tubular)
  list(
    HR = c(0.53, 0.6, 0.76),
    CI_lower = c(0.48, 0.56, 0.66),
    CI_upper = c(0.57, 0.65, 0.88),
    name = "Polyp Type: Not defined"
  ),
  # Polyp Types: Mixed (reference: Tubular)
  list(
    HR = c(1.37, 0.77, 0.93),
    CI_lower = c(1.30, 0.72, 0.80),
    CI_upper = c(1.45, 0.82, 1.07),
    name = "Polyp Type: Mixed"
  ),
  # Dysplasia: High grade (reference: Low grade)
  list(
    HR = c(2.86, 0.64, 0.63),
    CI_lower = c(2.54, 0.46, 0.31),
    CI_upper = c(3.22, 0.90, 1.28),
    name = "Dysplasia: High grade"
  ),
  # Number of Polyps: ≥3 (reference: <3)
  list(
    HR = c(1.69, 1.0, 0.99),
    CI_lower = c(1.60, 0.91, 0.80),
    CI_upper = c(1.79, 1.10, 1.23),
    name = "Number of Polyps: ≥3"
  ),
  # Number of Polyps: Not defined (reference: <3)
  list(
    HR = c(1.12, 1.58, 1.57),
    CI_lower = c(1.04, 1.46, 1.38),
    CI_upper = c(1.21, 1.71, 1.77),
    name = "Number of Polyps: Not defined"
  ),
  # Polyp Size: ≥10 mm (reference: <10)
  list(
    HR = c(1.63, 0.78, 0.9),
    CI_lower = c(1.53, 0.70, 0.73),
    CI_upper = c(1.73, 0.86, 1.11),
    name = "Polyp Size: ≥10 mm"
  ),
  # Polyp Size: Not Defined (reference: <10)
  list(
    HR = c(0.79, 0.98, 1.05),
    CI_lower = c(0.75, 0.93, 0.94),
    CI_upper = c(0.83, 1.04, 1.17),
    name = "Polyp Size: Not Defined"
  ),
  # Adenoma Type: High Risk (reference: Low Risk)
  list(
    HR = c(2.79, 1.16, 1.51),
    CI_lower = c(2.68, 1.09, 1.33),
    CI_upper = c(2.91, 1.24, 1.71),
    name = "Adenoma Type: High Risk"
  )
)

# Run meta-analysis for each set and combine results
results_list <- lapply(data_sets, function(set) {
  run_meta_analysis(set$HR, set$CI_lower, set$CI_upper, set$name)
})
combined_results <- bind_rows(results_list)

# Create a formatted table with kable
kable_table <- kable(
  combined_results,
  col.names = c("Set", "Pooled HR", "95% CI", "P-value", "Cochran's Q", "Q P-value", "I² (%)"),
  caption = "eTable 2: Meta-Analysis Results for Polyp Characteristics Across Time Periods",
  format = "markdown"
)

# Display the table
print(kable_table)




#etable 3

library(metafor)
library(dplyr)
library(knitr)

# Function to format p-value in the desired scientific notation (e.g., 1.2 × 10⁻¹⁵⁰)
format_pval_custom <- function(pval) {
  if (pval == 0) {
    return("< 2.22 × 10⁻³⁰⁸")  # R's machine precision limit for doubles
  }
  # Convert p-value to scientific notation
  sci_notation <- format(pval, scientific = TRUE)
  # Split into coefficient and exponent
  parts <- unlist(strsplit(sci_notation, "e"))
  coef <- as.numeric(parts[1])
  exp <- as.numeric(parts[2])
  # Round coefficient to 2 decimal places
  coef <- round(coef, 2)
  # Format as "coef × 10^exp"
  formatted <- paste0(coef, " × 10⁻", abs(exp))
  return(formatted)
}

# Function to perform meta-analysis and return results as a data frame
run_meta_analysis <- function(HR, CI_lower, CI_upper, set_name) {
  logHR <- log(HR)
  SE <- (log(CI_upper) - log(CI_lower)) / 3.92
  res <- rma(yi = logHR, sei = SE, method = "DL")
  
  results_df <- data.frame(
    Set = set_name,
    Pooled_HR = round(exp(res$b), 2),
    CI = paste(round(exp(res$ci.lb), 2), "-", round(exp(res$ci.ub), 2)),
    P_value = format_pval_custom(res$pval),
    Cochran_Q = round(res$QE, 2),
    Q_P_value = format_pval_custom(res$QEp),
    I2 = round(res$I2, 1)
  )
  return(results_df)
}

# Data sets for each polyp characteristic across ethnicities
data_sets <- list(
  # Polyp Types: Villous (reference: Tubular)
  list(
    HR = c(2.68, 3.13, 2.69, 2.42),
    CI_lower = c(2.41, 1.43, 0.62, 1.73),
    CI_upper = c(2.98, 6.84, 11.66, 3.39),
    name = "Polyp Type: Villous"
  ),
  # Polyp Types: Tubulovillous (reference: Tubular)
  list(
    HR = c(2.00, 1.96, 2.55, 1.77),
    CI_lower = c(1.81, 0.87, 1.10, 1.38),
    CI_upper = c(2.22, 4.43, 5.91, 2.28),
    name = "Polyp Type: Tubulovillous"
  ),
  # Polyp Types: Serrated (reference: Tubular)
  list(
    HR = c(1.30, 0.41, 0.43, 1.37),
    CI_lower = c(1.17, 0.13, 0.10, 0.95),
    CI_upper = c(1.44, 1.35, 1.87, 1.97),
    name = "Polyp Type: Serrated"
  ),
  # Polyp Types: Not defined (reference: Tubular)
  list(
    HR = c(0.58, 0.42, 0.36, 0.51),
    CI_lower = c(0.53, 0.24, 0.17, 0.40),
    CI_upper = c(0.65, 0.74, 0.77, 0.63),
    name = "Polyp Type: Not defined"
  ),
  # Polyp Types: Mixed (reference: Tubular)
  list(
    HR = c(1.34, 1.00, 0.83, 1.26),
    CI_lower = c(1.27, 0.65, 0.45, 1.07),
    CI_upper = c(1.42, 1.52, 1.54, 1.48),
    name = "Polyp Type: Mixed"
  ),
  # Dysplasia: High grade (reference: Low grade)
  list(
    HR = c(2.25, 4.90, 3.39, 2.84),
    CI_lower = c(1.97, 2.16, 1.27, 2.05),
    CI_upper = c(2.56, 11.12, 9.04, 3.93),
    name = "Dysplasia: High grade"
  ),
  # Number of Polyps: ≥3 (reference: <3)
  list(
    HR = c(1.54, 2.27, 0.57, 1.67),
    CI_lower = c(1.45, 1.47, 0.26, 1.42),
    CI_upper = c(1.63, 3.50, 1.23, 1.98),
    name = "Number of Polyps: ≥3"
  ),
  # Number of Polyps: Unknown (reference: <3)
  list(
    HR = c(1.27, 1.61, 0.87, 1.21),
    CI_lower = c(1.15, 0.97, 0.42, 0.97),
    CI_upper = c(1.40, 2.66, 1.80, 1.52),
    name = "Number of Polyps: Unknown"
  ),
  # Polyp Size: ≥10 mm (reference: <10)
  list(
    HR = c(1.51, 1.49, 1.92, 1.36),
    CI_lower = c(1.42, 0.88, 0.94, 1.12),
    CI_upper = c(1.61, 2.50, 3.94, 1.65),
    name = "Polyp Size: ≥10 mm"
  ),
  # Polyp Size: Unknown (reference: <10)
  list(
    HR = c(0.87, 0.93, 0.99, 0.93),
    CI_lower = c(0.82, 0.63, 0.56, 0.80),
    CI_upper = c(0.93, 1.38, 1.74, 1.09),
    name = "Polyp Size: Unknown"
  ),
  # Adenoma Type: High Risk (reference: Low Risk)
  list(
    HR = c(1.42, 1.55, 1.01, 1.41),
    CI_lower = c(1.29, 1.06, 0.61, 1.20),
    CI_upper = c(1.56, 2.26, 1.69, 1.65),
    name = "Adenoma Type: High Risk"
  )
)

# Run meta-analysis for each set and combine results
results_list <- lapply(data_sets, function(set) {
  run_meta_analysis(set$HR, set$CI_lower, set$CI_upper, set$name)
})
combined_results <- bind_rows(results_list)

# Create a formatted table with kable
kable_table <- kable(
  combined_results,
  col.names = c("Set", "Pooled HR", "95% CI", "P-value", "Cochran's Q", "Q P-value", "I² (%)"),
  caption = "eTable 3: Meta-Analysis Results for Polyp Characteristics Across Ethnicities for 5-year Follow-up",
  format = "markdown"
)

# Display the table
print(kable_table)

#etable 4

library(metafor)
library(dplyr)
library(knitr)

# Function to format p-value in the desired scientific notation (e.g., 1.2 × 10⁻¹⁵⁰)
format_pval_custom <- function(pval) {
  if (pval == 0) {
    return("< 2.22 × 10⁻³⁰⁸")  # R's machine precision limit for doubles
  }
  # Convert p-value to scientific notation
  sci_notation <- format(pval, scientific = TRUE)
  # Split into coefficient and exponent
  parts <- unlist(strsplit(sci_notation, "e"))
  coef <- as.numeric(parts[1])
  exp <- as.numeric(parts[2])
  # Round coefficient to 2 decimal places
  coef <- round(coef, 2)
  # Format as "coef × 10^exp"
  formatted <- paste0(coef, " × 10⁻", abs(exp))
  return(formatted)
}

# Function to perform meta-analysis and return results as a data frame
run_meta_analysis <- function(HR, CI_lower, CI_upper, set_name) {
  logHR <- log(HR)
  SE <- (log(CI_upper) - log(CI_lower)) / 3.92
  res <- rma(yi = logHR, sei = SE, method = "DL")
  
  results_df <- data.frame(
    Set = set_name,
    Pooled_HR = round(exp(res$b), 2),
    CI = paste(round(exp(res$ci.lb), 2), "-", round(exp(res$ci.ub), 2)),
    P_value = format_pval_custom(res$pval),
    Cochran_Q = round(res$QE, 2),
    Q_P_value = format_pval_custom(res$QEp),
    I2 = round(res$I2, 1)
  )
  return(results_df)
}

# Data sets for each polyp characteristic across sexes
data_sets <- list(
  # Polyp Types: Villous (reference: Tubular)
  list(
    HR = c(2.74, 2.59),
    CI_lower = c(2.40, 2.24),
    CI_upper = c(3.12, 3.00),
    name = "Polyp Type: Villous"
  ),
  # Polyp Types: Tubulovillous (reference: Tubular)
  list(
    HR = c(2.21, 1.80),
    CI_lower = c(1.93, 1.59),
    CI_upper = c(2.53, 2.04),
    name = "Polyp Type: Tubulovillous"
  ),
  # Polyp Types: Serrated (reference: Tubular)
  list(
    HR = c(1.36, 1.19),
    CI_lower = c(1.20, 1.02),
    CI_upper = c(1.55, 1.39),
    name = "Polyp Type: Serrated"
  ),
  # Polyp Types: Not defined (reference: Tubular)
  list(
    HR = c(0.59, 0.55),
    CI_lower = c(0.53, 0.49),
    CI_upper = c(0.66, 0.62),
    name = "Polyp Type: Not defined"
  ),
  # Polyp Types: Mixed (reference: Tubular)
  list(
    HR = c(1.43, 1.24),
    CI_lower = c(1.32, 1.15),
    CI_upper = c(1.55, 1.33),
    name = "Polyp Type: Mixed"
  ),
  # Dysplasia: High grade (reference: Low grade)
  list(
    HR = c(2.43, 2.30),
    CI_lower = c(2.03, 1.97),
    CI_upper = c(2.91, 2.68),
    name = "Dysplasia: High grade"
  ),
  # Number of Polyps: ≥3 (reference: <3)
  list(
    HR = c(1.64, 1.48),
    CI_lower = c(1.51, 1.38),
    CI_upper = c(1.78, 1.59),
    name = "Number of Polyps: ≥3"
  ),
  # Number of Polyps: Unknown (reference: <3)
  list(
    HR = c(1.27, 1.27),
    CI_lower = c(1.14, 1.14),
    CI_upper = c(1.42, 1.42),
    name = "Number of Polyps: Unknown"
  ),
  # Polyp Size: ≥10 mm (reference: <10)
  list(
    HR = c(1.60, 1.42),
    CI_lower = c(1.46, 1.31),
    CI_upper = c(1.74, 1.54),
    name = "Polyp Size: ≥10 mm"
  ),
  # Polyp Size: Unknown (reference: <10)
  list(
    HR = c(0.89, 0.87),
    CI_lower = c(0.83, 0.81),
    CI_upper = c(0.96, 0.94),
    name = "Polyp Size: Unknown"
  ),
  # Adenoma Type: High Risk (reference: Low Risk)
  list(
    HR = c(1.49, 1.34),
    CI_lower = c(1.34, 1.21),
    CI_upper = c(1.65, 1.49),
    name = "Adenoma Type: High Risk"
  )
)

# Run meta-analysis for each set and combine results
results_list <- lapply(data_sets, function(set) {
  run_meta_analysis(set$HR, set$CI_lower, set$CI_upper, set$name)
})
combined_results <- bind_rows(results_list)

# Create a formatted table with kable
kable_table <- kable(
  combined_results,
  col.names = c("Set", "Pooled HR", "95% CI", "P-value", "Cochran's Q", "Q P-value", "I² (%)"),
  caption = "eTable 4: Meta-Analysis Results for Polyp Characteristics Across Sexes for 5-year Follow-up",
  format = "markdown"
)

# Display the table
print(kable_table)







