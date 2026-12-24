#!/usr/bin/env Rscript

# Reproduce the diagnostic and inducer log RT models and supplementary tests.
# Run from the project folder with Rscript procdata_lmm.R.

trials <- read.csv("subject_data_lmm.csv")
weights <- read.csv("lmm_support/contrast_weights.csv", row.names = "id")
starts <- read.csv("lmm_support/optimizer_start.csv")
stopifnot(all(is.finite(trials$RT_ms) & trials$RT_ms > 200),
          !anyNA(trials$sbjID), setequal(trials$sbjID, 1:51),
          setequal(trials$sbjID[trials$CG == 3L], trials$sbjID[trials$CG == 2L]),
          sum(trials$CG == 3L) == 63751L, sum(trials$CG == 2L) == 63752L,
          !anyDuplicated(trials[c("sbjID", "info_day", "info_sessionNum", "info_trialNum")]))

# Numeric half-unit contrasts match the archived model specification.
model_formula <- logRT ~ Stimulation * Context * Previous * Current +
    (1 + Stimulation + Context + Previous + Current | Subject)
grid <- expand.grid(Current = c(-.5, .5), Previous = c(-.5, .5),
                    Context = c(-.5, .5), Stimulation = c(.5, -.5))
stopifnot(ncol(weights) == nrow(grid), all(rowSums(weights) == 0))

conditional <- c("CE_PreC_stim_x_context", "CE_PreI_stim_x_context",
                 "CSE_MC_minus_MI_sham", "CSE_MC_minus_MI_cathodal",
                 "CSE_cathodal_minus_sham_MC", "CSE_cathodal_minus_sham_MI")
follow_up <- c(
    "Sham_CE", "Cathodal_CE",
    "CSE_cathodal_minus_sham_MC", "CSE_cathodal_minus_sham_MI",
    "CE_PreC_cathodal_minus_sham_MC", "CE_PreC_cathodal_minus_sham_MI",
    "CE_PreI_cathodal_minus_sham_MC", "CE_PreI_cathodal_minus_sham_MI",
    "CE_PreC_MC_minus_MI_sham", "CE_PreC_MC_minus_MI_cathodal",
    "CE_PreI_MC_minus_MI_sham", "CE_PreI_MC_minus_MI_cathodal",
    "CSE_sham_MC_vs_zero", "CSE_sham_MI_vs_zero",
    "CSE_cathodal_MC_vs_zero", "CSE_cathodal_MI_vs_zero",
    "CSE_sham_overall", "LWPCE_sham_overall", "CSE_cathodal_overall", "LWPCE_cathodal_overall"
)

analyse <- function(cg) {
    block <- trials[trials$CG == cg, ]
    input <- data.frame(logRT = log(block$RT_ms), Subject = factor(block$sbjID),
                        Stimulation = 1.5 - block$Stimulation, Context = block$Context - 1.5,
                        Previous = block$Previous - 1.5, Current = block$Current - 1.5)
    fit <- lmerTest::lmer(
        model_formula, data = input, REML = TRUE,
        start = list(theta = starts[[paste0("CG", cg)]]),
        control = lme4::lmerControl(
            optimizer = "nloptwrap",
            optCtrl = list(maxeval = 10000L, ftol_abs = 1e-8, xtol_abs = 1e-8)
        )
    )

    fixed <- anova(fit, type = 3, ddf = "Satterthwaite")
    fixed_effects <- data.frame(CG = cg, Effect = rownames(fixed),
                                df1 = fixed$NumDF, df2 = fixed$DenDF,
                                F = fixed[["F value"]], p = fixed[["Pr(>F)"]])

    design <- model.matrix(delete.response(terms(fit, fixed.only = TRUE)), grid)
    stopifnot(identical(colnames(design), names(lme4::fixef(fit))))
    contrasts <- as.matrix(weights) %*% design
    tests <- lapply(seq_len(nrow(contrasts)), function(i) {
        lmerTest::contest1D(fit, contrasts[i, ], ddf = "Satterthwaite", confint = TRUE)
    })
    tests <- do.call(rbind, tests)
    comparisons <- data.frame(CG = cg, Contrast = rownames(contrasts),
                              Estimate = tests$Estimate, SE = tests[["Std. Error"]],
                              CI95_lower = tests$lower, CI95_upper = tests$upper,
                              df = tests$df, t = tests[["t value"]], p = tests[["Pr(>|t|)"]])
    interaction <- comparisons[match(conditional, comparisons$Contrast), ]
    # A one-degree-of-freedom interaction yields F = t^2.
    interaction$df1 <- 1L
    interaction$F <- interaction$t^2
    interaction <- interaction[c("CG", "Contrast", "Estimate", "SE", "CI95_lower",
                                 "CI95_upper", "df1", "df", "F", "p")]
    names(interaction)[names(interaction) == "df"] <- "df2"

    convergence <- fit@optinfo$conv
    summary <- data.frame(
        CG = cg, N_subjects = nlevels(input$Subject), N_trials = nrow(input),
        optimizer_code = convergence$opt, singular = lme4::isSingular(fit),
        convergence_messages = paste(convergence$lme4$messages, collapse = "; "),
        R_version = as.character(getRversion()),
        lme4_version = as.character(packageVersion("lme4")),
        lmerTest_version = as.character(packageVersion("lmerTest"))
    )
    list(fixed_effects = fixed_effects, conditional_interactions = interaction,
         follow_up = comparisons[match(follow_up, comparisons$Contrast), ],
         fit_summary = summary)
}

fits <- lapply(c(3L, 2L), analyse)
results <- lapply(names(fits[[1]]), function(sheet) rbind(fits[[1]][[sheet]], fits[[2]][[sheet]]))
names(results) <- names(fits[[1]])
writexl::write_xlsx(results, "lmm_logRT.xlsx")
print(results$fit_summary, row.names = FALSE)
