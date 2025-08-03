# 1. 加载函数定义
source("d:\\PRACTISE\\R-CODES\\func.r", encoding = "UTF-8")
# 2. 设置一个随机种子，这能确保您每次运行这段代码时，
#    都能得到完全相同的“随机”结果，方便复现

# ===================================================================
# 示例：生成一个随机序列并打印
# ===================================================================
# 设置随机种子
set.seed(123)

# 定义参数
n <- 120
block_sizes <- c(6)
levels <- c("药物A组", "安慰剂组")

my_random_seq <- generate_block_random_sequence(n, block_sizes, levels)

# ===================================================================
# 函数：计算随机序列的 DA 和 CG 指标
# 输入：一个由 generate_block_random_sequence() 生成的数据框
# 输出：一个包含 DA 和 CG 值的列表
# ===================================================================

calculate_randomness_metrics <- function(random_df) {
  # 确保输入是包含所需列的数据框
  if (!is.data.frame(random_df) || !all(c("treatment", "block.id", "block.size") %in% names(random_df))) {
    stop("输入必须是来自 generate_block_random_sequence() 的数据框，且包含 'treatment', 'block.id', 'block.size' 列。")
  }
  
  n_total <- nrow(random_df)
  treatments <- levels(factor(random_df$treatment))
  
  if (length(treatments) != 2) {
    stop("此函数目前仅为两个治疗组设计。")
  }
  
  # --- 初始化计数器 ---
  deterministic_assignments <- 0
  
  # --- 1. 优化 CG 计算 (猜对分配概率) ---
  # 初始化运行计数器和猜对次数
  count_A <- 0
  count_B <- 0
  correct_guesses <- 0.5 # 第一个受试者总是0.5的猜对概率
  
  # 从第二个受试者开始迭代，效率更高
  if (n_total > 1) {
    for (i in 2:n_total) {
      # 1. 根据上一个受试者的分配，更新计数器
      previous_treatment <- random_df$treatment[i - 1]
      if (previous_treatment == treatments[1]) {
        count_A <- count_A + 1
      } else {
        count_B <- count_B + 1
      }
      
      # 2. 根据历史不平衡性进行猜测
      guess <- NA
      if (count_A < count_B) guess <- treatments[1]
      else if (count_B < count_A) guess <- treatments[2]
      
      # 3. 评估猜测
      actual_assignment <- random_df$treatment[i]
      if (is.na(guess)) { # 如果历史数据平衡，则随机猜
        correct_guesses <- correct_guesses + 0.5
      } else if (guess == actual_assignment) { # 如果猜对
        correct_guesses <- correct_guesses + 1
      }
    }
  }
  
  # --- 2. 优化 DA 计算 (固定分配概率) ---
  # 使用 split-lapply 避免在循环中反复对数据框进行子集操作，效率更高
  block_dfs <- split(random_df[, c("treatment", "block.size")], random_df$block.id)
  
  da_counts_per_block <- lapply(block_dfs, function(current_block_df) {
    block_size <- nrow(current_block_df)
    # 如果区组大小小于等于1，不可能有确定性分配
    if (block_size <= 1) return(0)
    
    target_per_group <- block_size / 2
    count_A_in_block <- 0
    count_B_in_block <- 0
    
    # 遍历区组内的每个位置（除了最后一个）
    for (j in 1:(block_size - 1)) {
      # 更新区组内计数
      if (current_block_df$treatment[j] == treatments[1]) {
        count_A_in_block <- count_A_in_block + 1
      } else {
        count_B_in_block <- count_B_in_block + 1
      }
      
      # 检查是否在当前位置之后，分配变得确定
      if (count_A_in_block == target_per_group || count_B_in_block == target_per_group) {
        # 从下一个位置(j+1)到区组末尾的所有分配都是确定的
        # 返回此区组贡献的确定性分配数量
        return(block_size - j)
      }
    }
    # 如果循环完成都没有触发确定性分配，则此区组贡献为0
    return(0)
  })
  
  deterministic_assignments <- sum(unlist(da_counts_per_block))
  
  # --- 3. 计算最终指标值 ---
  return(list(DA = deterministic_assignments / n_total, CG = correct_guesses / n_total))
}


# 6. 调用函数计算 DA 和 CG 指标
metrics <- calculate_randomness_metrics(my_random_seq)

# 7. 打印结果
cat(sprintf("随机序列评估指标:\n"))
cat(sprintf("  - 固定分配概率 (DA): %.4f\n", metrics$DA))
cat(sprintf("  - 猜对分配概率 (CG): %.4f\n", metrics$CG))

# ===================================================================
# 8. 将模拟和寻找最优序列的过程封装成一个函数
# ===================================================================
find_optimal_sequence <- function(num_simulations, sample_size, block_sizes, treatment_levels) {

  # --- 初始化用于存储最佳结果的变量 ---
  best_sequence <- NULL
  min_metric_sum <- Inf
  best_metrics <- NULL
  best_integer_seed <- NA
  
  # --- 新增: 初始化一个数据框来存储所有模拟结果 ---
  all_results <- data.frame(
    seed = integer(num_simulations),
    DA = numeric(num_simulations),
    CG = numeric(num_simulations),
    DA_plus_CG = numeric(num_simulations)
  )

  cat(sprintf("\n开始模拟，将生成 %d 个随机序列以寻找最优解...\n", num_simulations))
  pb <- txtProgressBar(min = 0, max = num_simulations, style = 3)
  
  for (i in 1:num_simulations) {
    current_integer_seed <- sample.int(.Machine$integer.max, 1)
    set.seed(current_integer_seed)
    
    # 使用函数传入的参数严格生成序列
    current_seq <- generate_block_random_sequence(
      n = sample_size,
      levels = treatment_levels,
      block_sizes = block_sizes # 确保使用函数参数
    )
    
    current_metrics <- calculate_randomness_metrics(current_seq)
    current_metric_sum <- current_metrics$DA + current_metrics$CG
    
    # --- 新增: 将当前模拟结果存入数据框 ---
    all_results[i, ] <- c(current_integer_seed, current_metrics$DA, current_metrics$CG, current_metric_sum)

    if (current_metric_sum < min_metric_sum) {
      min_metric_sum <- current_metric_sum
      best_sequence <- current_seq
      best_integer_seed <- current_integer_seed
      best_metrics <- current_metrics
    }
    
    setTxtProgressBar(pb, i)
  }
  
  close(pb)
  
  # 将所有结果打包成一个列表返回
  return(list(
    best_sequence = best_sequence,
    best_metrics = best_metrics,
    best_integer_seed = best_integer_seed,
    min_metric_sum = min_metric_sum,
    all_simulation_results = all_results # --- 新增: 返回所有结果
  ))
}

# ===================================================================
# 9. 调用函数并报告结果
# ===================================================================

# --- 参数设置 ---

SIM_RUNS <- 1000
SAMPLE_SIZE <- 120
BLOCK_SIZES <- c(4) # 严格使用大小为4的区组
TREATMENT_LEVELS <- c("药物A组", "安慰剂组")

# 为了让模拟过程本身可复现，设置一个主种子
set.seed(20250801)

# 调用函数执行模拟，现在应该使用 generate_block_random_sequence
optimal_result <- find_optimal_sequence(
   num_simulations = SIM_RUNS,
  sample_size = SAMPLE_SIZE,
  block_sizes = BLOCK_SIZES,
  treatment_levels = TREATMENT_LEVELS
)

# --- 报告最终结果 ---
cat("\n\n模拟完成！\n")
cat("---------------------------------------------------\n")
cat(sprintf("在 %d 次模拟中找到的最佳随机序列信息：\n", SIM_RUNS))
cat(sprintf("  - 最小 DA + CG 值: %.4f\n", optimal_result$min_metric_sum))
cat(sprintf("  - 对应的 DA 值:    %.4f\n", optimal_result$best_metrics$DA))
cat(sprintf("  - 对应的 CG 值:    %.4f\n", optimal_result$best_metrics$CG))
cat("---------------------------------------------------\n")
cat(sprintf("用于重现此最佳序列的整数种子: %d\n", optimal_result$best_integer_seed))
cat("---------------------------------------------------\n")
cat("最佳随机序列的前10行：\n")
print(head(optimal_result$best_sequence, 10))
cat("\n最佳序列中使用的区组大小分布 (验证):\n")
print(table(optimal_result$best_sequence$block.size))

# --- 新增: 保存所有模拟结果到CSV文件 ---
results_filename <- "d:\\PRACTISE\\R-CODES\\simulation_results.csv"
write.csv(optimal_result$all_simulation_results, file = results_filename, row.names = FALSE, fileEncoding = "UTF-8")
cat("---------------------------------------------------\n")
cat(sprintf("所有 %d 次模拟的结果已保存到: %s\n", SIM_RUNS, results_filename))

# --- 验证重现性 ---
cat("\n--- 验证重现性 ---\n")
set.seed(optimal_result$best_integer_seed) # 使用找到的最佳整数种子

replicated_sequence <- generate_block_random_sequence(
   n = SAMPLE_SIZE,
  levels = TREATMENT_LEVELS,
  block_sizes = BLOCK_SIZES
)

cat("序列是否与最佳序列完全相同? ", identical(optimal_result$best_sequence, replicated_sequence), "\n")
