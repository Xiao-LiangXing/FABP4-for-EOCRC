

# 使用survival包计算生存概率
library(rms)
library(survival)

# 设置环境
mydata <- read.csv("TCGA_EOCRC.csv")
mydata$died <- mydata$vital == 1
ddist <- datadist(mydata)
options(datadist = "ddist")

# 构建模型
mydatacox <- cph(Surv(time, died) ~ Stage + FABP4 + Age, 
                 data = mydata, surv = TRUE, x = TRUE, y = TRUE)

# 创建生存概率函数
survival_prob <- function(lp, time) {
  # 获取基准风险函数
  base_surv <- survfit(mydatacox)
  # 找到最接近指定时间的生存概率
  time_index <- which.min(abs(base_surv$time - time))
  if (length(time_index) == 0) return(NA)
  base_surv_prob <- base_surv$surv[time_index]
  return(base_surv_prob ^ exp(lp))
}

# 定义不同时间点的生存概率函数
surv1 <- function(x) survival_prob(x, 365)
surv3 <- function(x) survival_prob(x, 1095)
surv5 <- function(x) survival_prob(x, 1825)
surv10 <- function(x) survival_prob(x, 3650)

# 绘制诺模图
nomogram <- nomogram(
  mydatacox,
  fun = list(surv1, surv3, surv5, surv10),
  funlabel = c("1-Year", "3-Year", "5-Year", "10-Year Survival"),
  lp = FALSE,
  fun.at = c(0.1, 0.3, 0.5, 0.7, 0.9)
)

# 保存为PDF - 调整到合适的尺寸
pdf("TCGA_EOCRC_nomogram_plot_with_example.pdf", width = 9, height = 6)

# 绘制图形 - 增大字体大小
plot(nomogram,
     col.grid = c("#0093B5", "#B07AA1"),
     col.axis = "darkblue",
     col.lab = "darkred",
     cex.axis = 0.9,    # 增大坐标轴字体
     cex.var = 1.0)     # 增大变量名称字体

# 获取第1个观测的数据
observation_1 <- mydata[1, ]
lp_1 <- predict(mydatacox, newdata = observation_1)

# 在诺模图上添加垂直线表示第1个观测
abline(v = lp_1, col = "red", lwd = 3, lty = 2)

# 计算第1个观测在不同时间点的生存概率
surv_prob_1yr <- surv1(lp_1)
surv_prob_3yr <- surv3(lp_1)
surv_prob_5yr <- surv5(lp_1)
surv_prob_10yr <- surv10(lp_1)

# 添加详细的图例 - 增大字体并调整位置
legend(x = 0.1, y = 0.4, 
       legend = c(
         paste("Observation 1 "),
         paste("Stage:", observation_1$Stage),
         paste("FABP4:", round(observation_1$FABP4, 2)),
         paste("Age:", observation_1$Age),
         "---",
         paste("1-Year Survival:", round(surv_prob_1yr * 100, 1), "%"),
         paste("3-Year Survival:", round(surv_prob_3yr * 100, 1), "%"),
         paste("5-Year Survival:", round(surv_prob_5yr * 100, 1), "%"),
         paste("10-Year Survival:", round(surv_prob_10yr * 100, 1), "%")
       ),
       col = c(NA, NA, NA, NA, NA, "black", "black", "black", "black"),
       lty = c(NA, NA, NA, NA, NA, NA, NA, NA, NA),
       lwd = c(NA, NA, NA, NA, NA, NA, NA, NA, NA),
       pch = c(NA, NA, NA, NA, NA, NA, NA, NA, NA),
       bty = "n",
       cex = 0.8,      # 增大图例字体
       text.col = c("darkred", "black", "black", "black", "black", 
                    "darkgreen", "darkgreen", "darkgreen", "darkgreen"))


# 添加标题
title(main = "Cox Proportional Hazards Model Nomogram\nwith Example Patient (Observation 1)",
      cex.main = 1.0)  # 适当调整标题大小

dev.off()







