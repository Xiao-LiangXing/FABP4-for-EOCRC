### 时间需要删除0
rm(list = ls())
library(survival)
library(survminer)
library(rms)

# 读取数据
mydata <- read.csv("TCGA_EOCRC.csv")
head(mydata) # 示例数据

## 根据nomogram要求处理数据
dd <- datadist(mydata)
options(datadist = "dd")

# 创建第一个模型（1年生存率）
f365 <- psm(Surv(time, status) ~ Stage + FABP4 + Age, 
            data = mydata, x = T, y = T, dist = 'lognormal') 

cal365 <- calibrate(f365, 
                    cmethod = 'KM', 
                    method = "boot", 
                    u = 365,   # 1年生存率
                    m = 50, 
                    B = 1000)

# 创建第二个模型（3年生存率）
f1095 <- psm(Surv(time, status) ~ Stage + FABP4 + Age, 
             data = mydata, x = T, y = T, dist = 'lognormal') 

cal1095 <- calibrate(f1095, 
                     cmethod = 'KM', 
                     method = "boot", 
                     u = 1095,  # 3年生存率
                     m = 50, 
                     B = 1000)

# 创建第三个模型（5年生存率）
f1825 <- psm(Surv(time, status) ~ Stage + FABP4 + Age, 
             data = mydata, x = T, y = T, dist = 'lognormal') 

cal1825 <- calibrate(f1825, 
                     cmethod = 'KM', 
                     method = "boot", 
                     u = 1825,  # 5年生存率
                     m = 50, 
                     B = 1000)

# 创建第四个模型（10年生存率）
f3650 <- psm(Surv(time, status) ~ Stage + FABP4 + Age, 
             data = mydata, x = T, y = T, dist = 'lognormal') 

cal3650 <- calibrate(f3650, 
                     cmethod = 'KM', 
                     method = "boot", 
                     u = 3650,  # 10年生存率
                     m = 50, 
                     B = 1000)

## 绘制合并的校准曲线
# 设置图形参数
par(mar = c(5, 5, 4, 2) + 0.1, 
    family = "sans",     # 使用无衬线字体
    cex.axis = 1.1,      # 坐标轴字体大小
    cex.lab = 1.2)       # 坐标轴标签字体大小

# 定义颜色和线型
colors <- c("#0093B5", "#FF7F0E", "#2CA02C", "#B07AA1")  # 
linetypes <- c(1, 2, 3, 4)  # 实线、虚线、点线、点划线

# 绘制第一个校准曲线（1年）
plot(cal365, lwd = 2.5, lty = linetypes[1],
     conf.int = TRUE,
     errbar.col = colors[1],
     col = colors[1],
     xlim = c(-0.05, 1.05), 
     ylim = c(-0.05, 1.05),
     xlab = "Predicted Probability of Survival",
     ylab = "Observed Survival Probability",
     subtitles = FALSE)

# 添加其他校准曲线
plot(cal1095, 
     lwd = 2.5, 
     lty = linetypes[2],
     conf.int = TRUE,
     errbar.col = colors[2],
     col = colors[2],
     add = TRUE)

plot(cal1825, 
     lwd = 2.5, 
     lty = linetypes[3],
     conf.int = TRUE,
     errbar.col = colors[3],
     col = colors[3],
     add = TRUE)

plot(cal3650, 
     lwd = 2.5, 
     lty = linetypes[4],
     conf.int = TRUE,
     errbar.col = colors[4],
     col = colors[4],
     add = TRUE)

# 添加对角线（理想校准线）
abline(0, 1, lty = 3, col = "gray40", lwd = 2)

# 添加网格线
grid(col = "gray80", lty = 3)

# 添加图例（放在图形内部右下方）
legend("bottomright", 
       legend = c("1-Year OS", "3-Year OS", "5-Year OS", "10-Year OS", "Ideal"),
       col = c(colors, "gray40"),
       lty = c(linetypes, 3),
       lwd = c(rep(2.5, 4), 2),
       bty = "o",                    # 有边框的图例
       box.col = "white",            # 边框颜色
       bg = rgb(1, 1, 1, 0.8),      # 半透明白色背景
       cex = 0.9,                    # 图例字体大小
       text.col = "black",           # 图例文字颜色
       inset = 0.02)                 # 稍微向内偏移

# 保存为透明背景的PDF矢量图
pdf("TCGA_EOCRC_calibration_curves_4models.pdf", width = 4, height = 4, 
    bg = "transparent")  # 透明背景

# 重新运行绘图代码
par(mar = c(5, 5, 4, 2) + 0.1, 
    family = "sans",
    cex.axis = 1.1,
    cex.lab = 1.2)

plot(cal365, lwd = 2.5, lty = linetypes[1],
     conf.int = TRUE,
     errbar.col = colors[1],
     col = colors[1],
     xlim = c(-0.05, 1.05), 
     ylim = c(-0.05, 1.05),
     xlab = "Predicted Probability of Survival",
     ylab = "Observed Survival Probability",
     subtitles = FALSE)

plot(cal1095, lwd = 2.5, lty = linetypes[2], 
     conf.int = TRUE, errbar.col = colors[2], col = colors[2], add = TRUE)
plot(cal1825, lwd = 2.5, lty = linetypes[3], 
     conf.int = TRUE, errbar.col = colors[3], col = colors[3], add = TRUE)
plot(cal3650, lwd = 2.5, lty = linetypes[4], 
     conf.int = TRUE, errbar.col = colors[4], col = colors[4], add = TRUE)

abline(0, 1, lty = 3, col = "gray40", lwd = 2)
grid(col = "gray80", lty = 3)

legend("bottomright", 
       legend = c("1-Year OS", "3-Year OS", "5-Year OS", "10-Year OS", "Ideal"),
       col = c(colors, "gray40"),
       lty = c(linetypes, 3),
       lwd = c(rep(2.5, 4), 2),
       bty = "o",
       box.col = "white",
       bg = rgb(1, 1, 1, 0.8),
       cex = 0.9,
       text.col = "black",
       inset = 0.02)

dev.off()

cat("校准曲线已保存为：calibration_curves_4models.pdf\n")