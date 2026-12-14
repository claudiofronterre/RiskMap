# print.summary.RiskMap formats a gaussian model with every optional section

    Code
      print(summary_object)
    Output
      -- Linear geostatistical model -------------------------------------------------
      glgpm(formula = y ~ cov + gp(nugget = TRUE) + re(i), data = gaussian_data,
          family = "gaussian")
      The identity link.
      The limits are those of 95% confidence intervals.
      
      Regression coefficients
                  Estimate Lower limit Upper limit StdErr z.value  p.value    
      (Intercept)     1.20        0.80        1.60   0.20     6.0 1.97e-09 ***
      cov            -0.40       -0.90        0.10   0.25    -1.6   0.1096    
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
      Offset included in the linear predictor
      
      Measurement error
                             Estimate Lower limit Upper limit
      Measurement error var.      0.3         0.1         0.9
      
      Spatial Gaussian process, Matern correlation with kappa = 0.5
                               Estimate Lower limit Upper limit
      Spatial process var.         0.50        0.25         1.0
      Spatial corr. scale (km)     0.20        0.05         0.8
      Variance of the nugget       0.10        0.02         0.5
      
      Unstructured random effects
                           Estimate Lower limit Upper limit
      i (random eff. var.)      0.4         0.2         0.8
      
      Log-likelihood  -12.3456
      AIC              38.6912

# print.summary.RiskMap reports a fixed measurement error variance

    Code
      print(summary_object)
    Output
      -- Linear geostatistical model -------------------------------------------------
      The identity link.
      The limits are those of 95% confidence intervals.
      
      Regression coefficients
                  Estimate Lower limit Upper limit StdErr z.value  p.value    
      (Intercept)     1.20        0.80        1.60   0.20     6.0 1.97e-09 ***
      cov            -0.40       -0.90        0.10   0.25    -1.6   0.1096    
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
      Offset included in the linear predictor
      
      Measurement error var. fixed at 0.1
      
      Spatial Gaussian process, Matern correlation with kappa = 0.5
                               Estimate Lower limit Upper limit
      Spatial process var.         0.50        0.25         1.0
      Spatial corr. scale (km)     0.20        0.05         0.8
      Variance of the nugget       0.10        0.02         0.5
      
      Unstructured random effects
                           Estimate Lower limit Upper limit
      i (random eff. var.)      0.4         0.2         0.8
      
      Log-likelihood  -12.3456
      AIC              38.6912

# print.summary.RiskMap formats binomial and poisson models

    Code
      print(binomial_summary)
    Output
      -- Binomial geostatistical model -----------------------------------------------
      The canonical logit link.
      The limits are those of 95% confidence intervals.
      
      Regression coefficients
                  Estimate Lower limit Upper limit StdErr z.value  p.value    
      (Intercept)     1.20        0.80        1.60   0.20     6.0 1.97e-09 ***
      cov            -0.40       -0.90        0.10   0.25    -1.6   0.1096    
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
      
      Spatial Gaussian process, Matern correlation with kappa = 0.5
                               Estimate Lower limit Upper limit
      Spatial process var.         0.50        0.25         1.0
      Spatial corr. scale (km)     0.20        0.05         0.8
      Variance of the nugget effect fixed at 0
      
      Log-likelihood  -12.3456

---

    Code
      print(poisson_summary)
    Output
      -- Poisson geostatistical model ------------------------------------------------
      The canonical log link.
      The limits are those of 95% confidence intervals.
      
      Regression coefficients
                  Estimate Lower limit Upper limit StdErr z.value  p.value    
      (Intercept)     1.20        0.80        1.60   0.20     6.0 1.97e-09 ***
      cov            -0.40       -0.90        0.10   0.25    -1.6   0.1096    
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
      
      Spatial Gaussian process, Matern correlation with kappa = 0.5
                               Estimate Lower limit Upper limit
      Spatial process var.         0.50        0.25         1.0
      Spatial corr. scale (km)     0.20        0.05         0.8
      Variance of the nugget effect fixed at 0.25
      
      Log-likelihood  -12.3456

# print.summary.RiskMap reports the certificate and the checks to review

    Code
      print(binomial_summary)
    Output
      -- Binomial geostatistical model -----------------------------------------------
      The canonical logit link.
      The limits are those of 95% confidence intervals.
      
      Regression coefficients
                  Estimate Lower limit Upper limit StdErr z.value  p.value    
      (Intercept)     1.20        0.80        1.60   0.20     6.0 1.97e-09 ***
      cov            -0.40       -0.90        0.10   0.25    -1.6   0.1096    
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
      
      Spatial Gaussian process, Matern correlation with kappa = 0.5
                               Estimate Lower limit Upper limit
      Spatial process var.         0.50        0.25         1.0
      Spatial corr. scale (km)     0.20        0.05         0.8
      Variance of the nugget effect fixed at 0
      
      Log-likelihood  -12.3456
      
      Monte Carlo maximum likelihood
      v Certified. The Monte Carlo error of the estimate is within 0.059 statistical
        standard errors (an approximate 95% bound, tolerance 0.1).
      v No check needs a look. See `check_computation()` for the details.

---

    Code
      print(binomial_summary)
    Output
      -- Binomial geostatistical model -----------------------------------------------
      The canonical logit link.
      The limits are those of 95% confidence intervals.
      
      Regression coefficients
                  Estimate Lower limit Upper limit StdErr z.value  p.value    
      (Intercept)     1.20        0.80        1.60   0.20     6.0 1.97e-09 ***
      cov            -0.40       -0.90        0.10   0.25    -1.6   0.1096    
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
      
      Spatial Gaussian process, Matern correlation with kappa = 0.5
                               Estimate Lower limit Upper limit
      Spatial process var.         0.50        0.25         1.0
      Spatial corr. scale (km)     0.20        0.05         0.8
      Variance of the nugget effect fixed at 0
      
      Log-likelihood  -12.3456
      
      Monte Carlo maximum likelihood
      x Not certified. The Newton correction of the estimate did not converge on the
        validation draws, so it was not applied, and the approximate 95% bound of
        0.041 statistical standard errors may not hold. Refit with a larger
        `max_draws` in `set_control_mcml()`.
      ! 2 checks need a look. See `check_computation()`.

# the summary of a cross-validation gives no area or limit for binary outcomes

    Code
      print(mixed)
    Output
      -- Cross-validation scores -----------------------------------------------------
      Parameters are fixed at the estimates from all the data.
      
      Scores over 4 test observations
         Model   CRPS   SCRPS           PIT area  Limit
       model_a 0.3750 -0.6500             0.0400 0.0600
       model_b 0.3488 -0.5000 not shown (binary)       
      i Lower is better for the CRPS and the SCRPS. The CRPS is in the units of the
        response.
      i The PIT area of a correct model is below the limit with a probability of 95%.
      i For binary outcomes (model_b) the PIT area is not a check of calibration and
        is not shown, and the CRPS is the Brier score.

---

    Code
      print(binary)
    Output
      -- Cross-validation ------------------------------------------------------------
      2 models assessed on 2 test sets of 3 and 2 observations. Parameters are fixed
      at the estimates from all the data.
      
      Scores over 4 test observations
         Model   CRPS   SCRPS
       model_a 0.3488 -0.6500
       model_b 0.3488 -0.5000
      i Lower is better for the CRPS and the SCRPS. The CRPS is in the units of the
        response, which are counts.
      i For binary outcomes the PIT area is not a check of calibration and is not
        shown, and the CRPS is the Brier score.
      
      i `summary()` with `reference` compares the models with one of them, and
        `plot()` draws the calibration curves or maps the scores.

# print() of the summary of a cross-validation formats its scores

    Code
      print(scores)
    Output
      -- Cross-validation scores -----------------------------------------------------
      Parameters are fixed at the estimates from all the data.
      
      Scores over 4 test observations
         Model   CRPS   SCRPS PIT area  Limit
       model_a 0.3750 -0.6500   0.0400 0.0600
       model_b 0.3250 -0.5000   0.0500 0.0700
      i Lower is better for the CRPS and the SCRPS. The CRPS is in the units of the
        response.
      i The PIT area of a correct model is below the limit with a probability of 95%.

---

    Code
      print(compared)
    Output
      -- Cross-validation scores -----------------------------------------------------
      Parameters are fixed at the estimates from all the data.
      
      Scores over 4 test observations
         Model   CRPS  CRPS difference   SCRPS SCRPS difference PIT area  Limit
       model_a 0.3750                  -0.6500                    0.0400 0.0600
       model_b 0.3250 -0.0500 (0.1500) -0.5000 +0.1500 (0.2179)   0.0500 0.0700
      i Lower is better for the CRPS and the SCRPS. The CRPS is in the units of the
        response.
      i The PIT area of a correct model is below the limit with a probability of 95%.
      i Differences are from model_a, and negative ones are in favour of the other
        model. Their standard errors, in brackets, treat the observations as
        independent.

# decisions on exceeding a threshold are pooled over the simulations

    Code
      print(summary(assessment))
    Output
      -- Results of the simulation study ---------------------------------------------
      3 simulations. Each measure is an average over the simulations, and each share
      of a table is pooled over them, with its Monte Carlo standard error in
      brackets.
      
      -- Areas (20) ------------------------------------------------------------------
      
      Decisions on exceeding 0.2
      The exceedance probability P(T > 0.2) is divided at 0.2 and 0.8. The Brier
      score measures its error, and the tables give, of the units truly on each side
      of 0.2, the share given each decision, pooled over the simulations.
       Model     Brier score Difference from a
           a 0.1000 (0.0115)                  
           b 0.0950 (0.0050)  -0.0150 (0.0050)
      b has results for 2 of the 3 simulations, over which its decisions are pooled.
      
      a
           Truth Decided below    Uncertain Decided above
       Below 0.2   82.8% (3.8)  13.8% (3.9)    3.4% (3.4)
       Above 0.2    6.2% (6.5) 43.8% (18.7)  50.0% (24.8)
      Of those decided above, 88.9% (10.7) are truly above.
      
      b
           Truth Decided below    Uncertain Decided above
       Below 0.2   85.0% (5.0)  15.0% (5.0)    0.0% (0.0)
       Above 0.2  10.0% (10.0) 30.0% (10.0)   60.0% (0.0)
      Of those decided above, 100.0% (0.0) are truly above.

# summary() of an assessment gives paired differences from the reference

    Code
      print(summary(assessment))
    Output
      -- Results of the simulation study ---------------------------------------------
      4 simulations. Each measure is an average over the simulations, with its Monte
      Carlo standard error in brackets. Coverage is that of 90% prediction intervals.
      
      -- Locations (10) --------------------------------------------------------------
      
       Model            RMSE             Bias    Coverage           Width
           a 0.1225 (0.0118) -0.0033 (0.0088) 90.0% (5.8) 0.3000 (0.0577)
           b 0.1440 (0.0143)  0.0100 (0.0071) 90.0% (7.1) 0.5000 (0.0408)
      a has results for 3 of the 4 simulations.
      
      Differences from a, over the 3 simulations where both have results
       Model             RMSE             Bias   Coverage            Width
           b +0.0104 (0.0039) +0.0100 (0.0000) +6.7 (3.3) +0.1667 (0.0333)
      A difference of bias or coverage gives only its direction. The better bias is
      nearer zero, and the better coverage nearer the level of the intervals.

# print.summary.RiskMap_assess_simulation formats one spatial scale

    Code
      print(summary_object)
    Output
      -- Results of the simulation study ---------------------------------------------
      2 simulations. Each measure is an average over the simulations, and each share
      of a table is pooled over them, with its Monte Carlo standard error in
      brackets.
      
      -- Locations -------------------------------------------------------------------
      
       Model            RMSE
       model 0.3873 (0.0387)
      
      The classification is pooled over the simulations, with standard errors in
      brackets.
      
      Classification by model
       Class  Sensitivity  Specificity          PPV          NPV
         low 88.9% (12.3)  72.7% (6.6) 72.7% (11.6)  88.9% (9.9)
        high  72.7% (6.6) 88.9% (12.3)  88.9% (9.9) 72.7% (11.6)
      Correctly classified, 80.0% (10.0).

# print.summary.RiskMap_assess_simulation labels each spatial scale

    Code
      print(summary_object)
    Output
      -- Results of the simulation study ---------------------------------------------
      2 simulations. Each measure is an average over the simulations, and each share
      of a table is pooled over them, with its Monte Carlo standard error in
      brackets.
      
      -- Locations -------------------------------------------------------------------
      
       Model            RMSE
       model 0.3873 (0.0387)
      
      The classification is pooled over the simulations, with standard errors in
      brackets.
      
      Classification by model
       Class  Sensitivity  Specificity          PPV          NPV
         low 88.9% (12.3)  72.7% (6.6) 72.7% (11.6)  88.9% (9.9)
        high  72.7% (6.6) 88.9% (12.3)  88.9% (9.9) 72.7% (11.6)
      Correctly classified, 80.0% (10.0).
      
      -- Areas -----------------------------------------------------------------------
      
       Model            RMSE
       model 0.3873 (0.0387)
      
      The classification is pooled over the simulations, with standard errors in
      brackets.
      
      Classification by model
       Class  Sensitivity  Specificity          PPV          NPV
         low 88.9% (12.3)  72.7% (6.6) 72.7% (11.6)  88.9% (9.9)
        high  72.7% (6.6) 88.9% (12.3)  88.9% (9.9) 72.7% (11.6)
      Correctly classified, 80.0% (10.0).

