# 問題一（含補丁）
# ---------------------------------------------------------
# Portable project paths: RStudio (including Run/Source) and Rscript
# ---------------------------------------------------------
get_script_dir <- function() {
  # RStudio source editor: works when running the whole file or selected lines
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    editor_path <- tryCatch(rstudioapi::getSourceEditorContext()$path,
                            error = function(e) "")
    if (length(editor_path) == 1L && nzchar(editor_path) && file.exists(editor_path)) {
      return(dirname(normalizePath(editor_path, winslash = "/", mustWork = TRUE)))
    }

    active_path <- tryCatch(rstudioapi::getActiveDocumentContext()$path,
                            error = function(e) "")
    if (length(active_path) == 1L && nzchar(active_path) && file.exists(active_path)) {
      return(dirname(normalizePath(active_path, winslash = "/", mustWork = TRUE)))
    }
  }

  # Rscript execution
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg)) {
    script_path <- sub("^--file=", "", file_arg[[1]])
    return(dirname(normalizePath(script_path, winslash = "/", mustWork = TRUE)))
  }

  # source("path/to/file.R") execution
  frames <- sys.frames()
  for (i in rev(seq_along(frames))) {
    ofile <- frames[[i]]$ofile
    if (!is.null(ofile) && length(ofile) == 1L && nzchar(ofile) && file.exists(ofile)) {
      return(dirname(normalizePath(ofile, winslash = "/", mustWork = TRUE)))
    }
  }

  # Last-resort fallback for running selected console commands: only accept
  # the current directory if the project CSV is actually present there.
  expected_csv <- "complete_sample_2012_2021.csv"
  if (file.exists(file.path(getwd(), expected_csv))) {
    warning("無法取得 R 檔案路徑；改以目前工作目錄作為專案資料夾：", getwd())
    return(normalizePath(getwd(), winslash = "/", mustWork = TRUE))
  }

  stop("無法判斷 R 檔案位置。請先儲存 R 檔，並在 RStudio 編輯器中執行；或確認工作目錄內有 complete_sample_2012_2021.csv。")
}

script_dir <- get_script_dir()
setwd(script_dir)
output_dir <- file.path(script_dir, "output")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
data_file <- file.path(script_dir, "complete_sample_2012_2021.csv")
if (!file.exists(data_file)) stop("找不到資料檔：", data_file)
install.packages(c("lmtest", "sandwich"))

# Try 1:資料處理初嘗試----
library(tidyverse)
library(rpart)
library(rpart.plot)
library(glmnet)

# 1. 讀取合併檔並建立對數經濟指標與福祉分群
df <- read_csv(data_file, show_col_types = FALSE) %>%
  rename(
    gdp_pc_ppp = WB_WDI_NY_GDP_PCAP_PP_KD,
    unemp_rate = WB_WDI_SL_UEM_TOTL_ZS
  ) %>%
  mutate(
    log_gdp = log(gdp_pc_ppp),
    log_gnipc = log(gnipc)
  )

# 核心完整樣本（排除缺漏嚴重的 social_support 以便做 2012-2020 主分析）
df_core <- df %>%
  filter(!is.na(life_eval), !is.na(gdp_pc_ppp), !is.na(unemp_rate),
         !is.na(hdi), !is.na(gnipc), !is.na(suicide_rate)) %>%
  mutate(
    wb_tier = ntile(life_eval, 3) %>%
      factor(levels = 1:3, labels = c("Low_WB", "Mid_WB", "High_WB")),
    high_wb = as.integer(life_eval >= median(life_eval, na.rm = TRUE))
  )

# 2. 嘗試 1：五大洲各挑 1 個完整國家（範例：BEN, BRA, IDN, BEL, AUS）
five_countries <- df_core %>%
  filter(iso3 %in% c("BEN", "BRA", "IDN", "BEL", "AUS"))

ols_5c <- lm(life_eval ~ log_gdp + unemp_rate + suicide_rate + factor(iso3), data = five_countries)
glm_5c <- glm(life_eval ~ log_gdp + unemp_rate + hdi + suicide_rate,
              data = five_countries, family = Gamma(link = "log"))

# 3. 嘗試 2：分類樹（rpart）分群
tree_fit <- rpart(
  wb_tier ~ gdp_pc_ppp + gnipc + hdi + unemp_rate + suicide_rate,
  data = df_core,
  method = "class",
  control = rpart.control(maxdepth = 3, minbucket = 25)
)
df_core$leaf_node <- tree_fit$where

# 每個葉節點各抽 1 筆代表樣本
set.seed(42)
leaf_samples <- df_core %>%
  group_by(leaf_node) %>%
  slice_sample(n = 1) %>%
  ungroup()

# 4. 全體核心樣本：OLS、GLM、Logit、LASSO
ols_all <- lm(life_eval ~ log_gdp + unemp_rate + hdi + suicide_rate + factor(leaf_node), data = df_core)
glm_all <- glm(life_eval ~ log_gdp + unemp_rate + hdi + suicide_rate,
               data = df_core, family = gaussian(link = "identity"))
logit_all <- glm(high_wb ~ log_gdp + unemp_rate + hdi + suicide_rate,
                 data = df_core, family = binomial(link = "logit"))

x_mat <- model.matrix(~ log_gdp + log_gnipc + hdi + unemp_rate + suicide_rate - 1, data = df_core)
lasso_cv <- cv.glmnet(x_mat, df_core$life_eval, alpha = 1)
coef(lasso_cv, s = "lambda.min")

#Try 2: 可視化圖表----
library(tidyverse)
library(rpart)
library(rpart.plot)
library(glmnet)

# 1. 準備分析資料（延續你的 merged_hdr_who_whr_wdi_2012_2021.csv）
df <- read_csv(data_file, show_col_types = FALSE) %>%
  rename(
    gdp_pc_ppp = WB_WDI_NY_GDP_PCAP_PP_KD,
    unemp_rate = WB_WDI_SL_UEM_TOTL_ZS
  ) %>%
  mutate(
    log_gdp = log(gdp_pc_ppp),
    log_gnipc = log(gnipc)
  )

df_core <- df %>%
  filter(
    !is.na(life_eval), !is.na(gdp_pc_ppp), !is.na(unemp_rate),
    !is.na(hdi), !is.na(gnipc), !is.na(suicide_rate)
  ) %>%
  mutate(
    wb_tier = ntile(life_eval, 3) %>%
      factor(levels = 1:3, labels = c("Low_WB", "Mid_WB", "High_WB")),
    high_wb = as.integer(life_eval >= median(life_eval, na.rm = TRUE))
  )

# ---------------------------------------------------------
# 圖 1：人均 GDP (PPP, 對數尺度) 與自覺福祉散佈圖
# ---------------------------------------------------------
p1 <- ggplot(df_core, aes(x = gdp_pc_ppp, y = life_eval, color = wb_tier)) +
  geom_point(alpha = 0.55, size = 2) +
  geom_smooth(aes(group = 1), method = "lm", formula = y ~ log(x),
              color = "black", linetype = "dashed", se = FALSE) +
  scale_x_log10(labels = scales::comma) +
  labs(
    title = "GDP per Capita (PPP, Log Scale) vs. Life Evaluation",
    x = "GDP per Capita, PPP (log10 scale)",
    y = "Life Evaluation (WHR)",
    color = "Well-being Tier"
  ) +
  theme_minimal()

print(p1)
ggsave(filename = file.path(output_dir, "Q1_figure_1_gdp_life_eval.png"), plot = p1, width = 10, height = 7, dpi = 300)

# ---------------------------------------------------------
# 圖 2：五大區域代表國家歷年自覺福祉軌跡
# ---------------------------------------------------------
five_isos <- c("BEN", "BRA", "IDN", "BEL", "AUS")

p2 <- df_core %>%
  filter(iso3 %in% five_isos) %>%
  ggplot(aes(x = year, y = life_eval, color = iso3, group = iso3)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.2) +
  scale_x_continuous(breaks = 2012:2021) +
  labs(
    title = "Life Evaluation Trajectory Across 5 Representative Countries",
    x = "Year",
    y = "Life Evaluation (WHR)",
    color = "Country (ISO3)"
  ) +
  theme_minimal()

print(p2)
ggsave(filename = file.path(output_dir, "Q1_figure_2_country_trajectory.png"), plot = p2, width = 10, height = 7, dpi = 300)

# ---------------------------------------------------------
# 圖 3：分類樹（Decision Tree）分群圖
# ---------------------------------------------------------
tree_fit <- rpart(
  wb_tier ~ gdp_pc_ppp + gnipc + hdi + unemp_rate + suicide_rate,
  data = df_core,
  method = "class",
  control = rpart.control(maxdepth = 3, minbucket = 25)
)

# rpart.plot 會直接畫出獨立圖形；若要存成獨立檔案可先開 png()
p3_plot <- function() {
  rpart.plot(
    tree_fit,
    type = 2,
    extra = 104,
    fallen.leaves = TRUE,
    main = "Decision Tree Classification of Well-Being Tiers"
  )
}
png(file.path(output_dir, "Q1_figure_3_decision_tree.png"), width = 1800, height = 1200, res = 200)
p3_plot()
dev.off()

# ---------------------------------------------------------
# 圖 4：LASSO 標準化係數橫條圖
# ---------------------------------------------------------
x_cols <- c("log_gdp", "log_gnipc", "hdi", "unemp_rate", "suicide_rate")
x_scaled <- scale(df_core[, x_cols])

set.seed(42)
lasso_cv <- cv.glmnet(x_scaled, df_core$life_eval, alpha = 1)
lasso_coef <- as.matrix(coef(lasso_cv, s = "lambda.min"))[-1, , drop = FALSE]

lasso_df <- tibble(
  feature = rownames(lasso_coef),
  std_coef = as.numeric(lasso_coef[, 1])
) %>%
  mutate(
    feature = fct_reorder(feature, std_coef),
    direction = if_else(std_coef >= 0, "Positive", "Negative")
  )

p4 <- ggplot(lasso_df, aes(x = feature, y = std_coef, fill = direction)) +
  geom_col(width = 0.65) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.6) +
  coord_flip() +
  labs(
    title = "LASSO Standardized Effects on Life Evaluation",
    x = NULL,
    y = "Standardized Coefficient (at lambda.min)",
    fill = "Effect Direction"
  ) +
  theme_minimal()

print(p4)
ggsave(filename = file.path(output_dir, "Q1_figure_4_lasso_coefficients.png"), plot = p4, width = 10, height = 7, dpi = 300)

# =========================================================
# Try 3: 回答核心問題「經濟成長是否真的提升心理福祉？」
# =========================================================
library(tidyverse)

# 1. 計算每個國家內部的「年度經濟成長率」與「福祉變化量」
df_panel <- df_core %>%
  arrange(iso3, year) %>%
  group_by(iso3) %>%
  mutate(
    # 連續年份才計算成長率
    year_diff = year - lag(year),
    gdp_growth = if_else(year_diff == 1, (gdp_pc_ppp - lag(gdp_pc_ppp)) / lag(gdp_pc_ppp) * 100, NA_real_),
    delta_life_eval = if_else(year_diff == 1, life_eval - lag(life_eval), NA_real_),
    delta_suicide = if_else(year_diff == 1, suicide_rate - lag(suicide_rate), NA_real_),
    delta_unemp = if_else(year_diff == 1, unemp_rate - lag(unemp_rate), NA_real_)
  ) %>%
  ungroup() %>%
  # 沿用圖 3 決策樹切出的關鍵門檻 (gnipc = 17,000) 分成兩大發展階段
  mutate(
    income_group = if_else(gnipc < 17000, "Low-Income (< $17k GNI)", "High-Income (>= $17k GNI)")
  ) %>%
  filter(!is.na(gdp_growth))

# 2. 雙向固定效果模型 (Two-Way Fixed Effects: 控制國家固定特質 + 年份共同衝擊)
# 模型 A：經濟成長率對「自覺福祉 (life_eval)」的真實影響
fe_wellbeing <- lm(
  life_eval ~ gdp_growth + unemp_rate + factor(iso3) + factor(year),
  data = df_panel
)

# 模型 B：經濟成長率對「自殺率 (suicide_rate)」的真實影響
fe_suicide <- lm(
  suicide_rate ~ gdp_growth + unemp_rate + factor(iso3) + factor(year),
  data = df_panel
)

# 查看關鍵變數 (gdp_growth 與 unemp_rate) 的因果係數與顯著性
summary(fe_wellbeing)$coefficients[c("gdp_growth", "unemp_rate"), ]
summary(fe_suicide)$coefficients[c("gdp_growth", "unemp_rate"), ]

# ---------------------------------------------------------
# 圖 5：核心結論圖——經濟成長率 vs. 福祉變化（開發中國家 vs. 已開發國家）
# ---------------------------------------------------------
p5 <- ggplot(df_panel, aes(x = gdp_growth, y = delta_life_eval, color = income_group)) +
  geom_point(alpha = 0.35, size = 1.8) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 1.2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
  coord_cartesian(xlim = c(-15, 15), ylim = c(-1.5, 1.5)) + # 排除極端戰亂異常值以利視覺化
  facet_wrap(~ income_group) +
  labs(
    title = "Does Economic Growth Actually Improve Well-Being?",
    subtitle = "Annual GDP Growth Rate (%) vs. Change in Life Evaluation (Split by Tree Threshold $17k)",
    x = "Annual GDP per Capita Growth Rate (%)",
    y = "Annual Change in Life Evaluation (Δ WHR)",
    color = "Development Stage"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

print(p5)
ggsave(filename = file.path(output_dir, "Q1_figure_5_growth_wellbeing.png"), plot = p5, width = 10, height = 7, dpi = 300)

# ---------------------------------------------------------
# 圖 2（改版）：五大代表國家年度福祉變化量 (Δ Life Evaluation)
# 形式：分面正負長條圖（Diverging Bar Chart）
# ---------------------------------------------------------
five_isos <- c("BEN", "BRA", "IDN", "BEL", "AUS")

df_delta_5c <- df_core %>%
  filter(iso3 %in% five_isos) %>%
  arrange(iso3, year) %>%
  group_by(iso3) %>%
  mutate(
    year_diff = year - lag(year),
    # 僅在連續年份（相差 1 年）計算前後差，避免把 2014-2012 兩年差誤算成單年變化
    delta_life_eval = if_else(year_diff == 1, life_eval - lag(life_eval), NA_real_)
  ) %>%
  ungroup() %>%
  filter(!is.na(delta_life_eval)) %>%
  mutate(
    direction = if_else(delta_life_eval >= 0, "Increase", "Decrease"),
    iso3 = factor(iso3, levels = five_isos)
  )

p2_delta <- ggplot(df_delta_5c, aes(x = factor(year), y = delta_life_eval, fill = direction)) +
  geom_hline(yintercept = 0, color = "gray35", linewidth = 0.5) +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_text(
    aes(
      label = sprintf("%+.2f", delta_life_eval),
      vjust = if_else(delta_life_eval >= 0, -0.35, 1.35)
    ),
    size = 3
  ) +
  # 若想比較「各國變化幅度大小」，可改成 scales = "fixed"
  # 若想看清「各國自己的微幅轉折細節」，維持 scales = "free_y"
  facet_wrap(~ iso3, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c("Increase" = "#1B9E77", "Decrease" = "#D95F02")) +
  scale_y_continuous(expand = expansion(mult = c(0.25, 0.25))) +
  labs(
    title = "Annual Change in Life Evaluation (Δ WHR)",
    subtitle = "Year-over-year differences across 5 representative countries (2015–2021; 2013–2014 gap excluded)",
    x = "Year (compared to previous year)",
    y = "Δ Life Evaluation (t − [t−1])",
    fill = "Direction"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "top",

# Output folder for generated files: output/ (relative to this R script)
