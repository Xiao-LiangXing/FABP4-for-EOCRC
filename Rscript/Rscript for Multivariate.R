library(survival)
Data <- read.csv("TCGA_EOCRC.csv")
cox2 <- coxph(Surv(os, vital) ~ FABP5 + Age + Stage , data = Data)
cox2
summary(cox2)
results <- data.frame(
  Variable = names(cox2$coefficients),
  coef = cox2$coefficients,
  exp_coef = exp(cox2$coefficients),
  se = summary(cox2)$coefficients[, "se(coef)"],
  z = summary(cox2)$coefficients[, "z"],
  p = summary(cox2)$coefficients[, "Pr(>|z|)"],
  lower_95 = summary(cox2)$conf.int[, "lower .95"],
  upper_95 = summary(cox2)$conf.int[, "upper .95"])
write.csv(results, " TCGA_EOCRC _Mul.csv", row.names = FALSE)
