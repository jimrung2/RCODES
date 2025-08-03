# 函数：生成区组随机序列
# 输入：
#   - n: 目标样本量（需要分配的总样本数量）
#   - block_sizes: 一个向量，包含可能的区组大小（例如 c(4, 6)）
#   - levels: 一个向量，包含处理组的名称（例如 c("A", "B")）
# 输出：一个数据框，包含处理分配、区组 ID 和区组大小
generate_block_random_sequence <- function(n, block_sizes, levels) {
  num_levels <- length(levels)

  if (num_levels < 2) {
    stop("治疗组数量 (levels) 必须至少为2。")
  }
  
  # 检查所有区组大小是否为治疗组数量的倍数，这是区组随机化的基本要求
  if (any(block_sizes %% num_levels != 0)) {
    stop("所有区组大小 (block_sizes) 必须是治疗组数量 (length(levels)) 的整数倍。")
  }
  
  # --- 优化: 区分固定区组和可变区组的处理路径 ---

  # 路径1: 固定区组大小 (更高效的向量化操作)
  if (length(block_sizes) == 1) {
    block_size <- block_sizes[1]
    
    # 计算需要多少个区组来覆盖目标样本量 n
    num_blocks <- ceiling(n / block_size)
    
    # 如果目标样本量为0或负数，则返回空数据框
    if (num_blocks <= 0) {
      return(data.frame(treatment=character(), block.id=integer(), block.size=integer()))
    }
    
    # 计算最终的总样本量
    total_n <- num_blocks * block_size

    # 如果实际生成的样本量大于目标，发出提示
    if (total_n > n) {
        message(paste0("提示: 为确保区组完整性，生成的序列总样本量为 ", total_n, " (目标样本量为 ", n, ")。"))
    }

    # 生成每个区组内的基础治疗单位
    treatments_per_block <- rep(levels, times = block_size / num_levels)

    # 对每个区组进行随机排序，并一次性生成所有治疗分配
    all_treatments <- unlist(lapply(1:num_blocks, function(i) sample(treatments_per_block)))

    # 高效地创建最终的数据框
    final_sequence <- data.frame(
        treatment = all_treatments,
        block.id = rep(1:num_blocks, each = block_size),
        block.size = rep(block_size, times = total_n),
        stringsAsFactors = FALSE
    )
  } else {
    # 路径2: 可变区组大小 (使用原有循环逻辑)
    block_list <- list()
    current_block_id <- 1
    allocated_samples <- 0
      
    while (allocated_samples < n) {
      block_size <- sample(block_sizes, 1)
      treatment_sequence <- sample(rep(levels, times = block_size / num_levels))
      
      block_list[[current_block_id]] <- data.frame(
        treatment = treatment_sequence,
        block.id = current_block_id,
        block.size = block_size,
        stringsAsFactors = FALSE
      )
      
      allocated_samples <- allocated_samples + block_size
      current_block_id <- current_block_id + 1
    }
    
    if (length(block_list) == 0) {
      return(data.frame(treatment=character(), block.id=integer(), block.size=integer()))
    }

    final_sequence <- do.call(rbind, block_list)
    
    if (nrow(final_sequence) > n) {
      message(paste0("提示: 生成的序列总样本量 (", nrow(final_sequence), ") 超过了目标样本量 (", n, ")，以确保最后一个区组的完整性。"))
    }
  }

  return(final_sequence)
}
# 示例用法
# 设置随机种子
set.seed(123)

# 定义参数
n <- 120
    
block_sizes <- c(6)
levels <- c("A", "B")

# 生成随机序列
my_random_seq <- generate_block_random_sequence(n, block_sizes, levels)

print(my_random_seq)