# 检查并安装/加载 'isotone' 和 'boot' 包
if (!requireNamespace("isotone", quietly = TRUE)) {
  install.packages("isotone")
}
if (!requireNamespace("boot", quietly = TRUE)) {
  install.packages("boot")
}
library(isotone) # 用于单调回归（PAVA）
library(boot)    # 用于自助法

# --- 1. 输入数据 ---
dose   <- c(1, 2, 4, 8, 16)
toxic  <- c(0, 1, 3, 7, 9)
n      <- c(3, 4, 5, 8, 10)

# --- 2. 主函数：计算目标毒性概率对应的剂量（如 ED90） ---
getED90 <- function(dose, toxic, n, target = 0.9) {
  # --- 输入验证 ---
  stopifnot(
    is.numeric(dose), is.numeric(toxic), is.numeric(n),
    length(dose) == length(toxic),
    length(toxic) == length(n),
    length(dose) > 1,
    all(n > 0),
    all(toxic >= 0),
    all(toxic <= n),
    target > 0 && target < 1
  )

  # --- 数据准备 ---
  data_df <- data.frame(dose, toxic, n)
  data_df <- data_df[order(data_df$dose), ]
  
  # 计算原始毒性比例
  p_raw <- data_df$toxic / data_df$n
  
  # --- PAVA 单调回归 ---
  p_iso <- gpava(data_df$dose, p_raw, weights = data_df$n)$x
  
  # --- 寻找目标剂量 ---
  idx <- which(p_iso >= target)[1]
  
  # --- 处理边界情况 ---
  if (is.na(idx)) {
    warning(paste("目标概率", target, "超出现有数据范围。返回观察到的最大剂量。"))
    return(max(data_df$dose))
  }
  
  if (idx == 1) {
    if (p_iso[1] == target) {
        return(data_df$dose[1])
    }
    warning(paste("目标概率", target, "低于或在最低剂量水平。返回观察到的最小剂量。"))
    return(min(data_df$dose))
  }
  
  # --- 线性插值 ---
  x1 <- data_df$dose[idx - 1]
  x2 <- data_df$dose[idx]
  y1 <- p_iso[idx - 1]
  y2 <- p_iso[idx]
  
  if (y2 == y1) {
    return(x1)
  }
  
  estimated_dose <- x1 + (target - y1) * (x2 - x1) / (y2 - y1)
  
  return(estimated_dose)
}

# --- 3. 自助法函数 ---
bootED90 <- function(data, indices, target = 0.9) {
  d <- data[indices, ]
  # 在重采样数据上调用主函数
  getED90(d$dose, d$toxic, d$n, target)
}

# --- 4. 主分析流程 ---
# 构造数据框
df <- data.frame(dose, toxic, n)

# 计算ED90的点估计
ed90_estimate <- getED90(df$dose, df$toxic, df$n, target = 0.9)

# 自助重采样
set.seed(123)
bootResult <- boot(df, bootED90, R = 1000, target = 0.9)

# 计算bootstrap中位数
boot_median_ed90 <- median(bootResult$t)

# 提取95%偏差校正置信区间 (BCA)
ci_result <- boot.ci(bootResult, type = "bca")
ci_lower <- ci_result$bca[4]
ci_upper <- ci_result$bca[5]

# --- 5. 结果整理与输出 ---
# --- 5a. ED90 摘要统计 ---
summary_results_df <- data.frame(
  TargetProbability = 0.9,
  EstimatedDose = ed90_estimate,
  Bootstrap_Median_ED90 = boot_median_ed90,
  ConfidenceInterval_Lower = ci_lower,
  ConfidenceInterval_Upper = ci_upper
)

# --- 5b. PAVA 详细结果 ---
# 为保证顺序正确，重新排序并计算PAVA
data_sorted <- df[order(df$dose), ]
p_raw <- data_sorted$toxic / data_sorted$n
p_iso <- gpava(data_sorted$dose, p_raw, weights = data_sorted$n)$x

# 创建PAVA详细结果数据框
pava_details_df <- data.frame(
  Dose = data_sorted$dose,
  Toxic = data_sorted$toxic,
  N = data_sorted$n,
  Raw_Probability = p_raw,
  PAVA_Probability = p_iso
)

# --- 5c. 将所有结果写入同一个CSV文件 ---
# 首先写入摘要统计（覆盖旧文件）
write.csv(summary_results_df, "PAVA.CSV", row.names = FALSE)

# 追加一个空行和标题用于分隔
cat("\nPAVA Results for Input Data:\n", file = "PAVA.CSV", append = TRUE)

# 追加PAVA详细结果
write.csv(pava_details_df, "PAVA.CSV", row.names = FALSE, append = TRUE)


# 在控制台打印结果以供查阅
print("分析完成，结果已保存到 PAVA.CSV。")
print("--- ED90 Summary ---")
print(summary_results_df)
print("--- PAVA Details ---")
print(pava_details_df)