#問題三
#############################################################
##### Q3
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
# 載入套件
library(dplyr)
library(tidyr)
library(rpart)
library(rpart.plot)
library(pROC)

# 讀取已整合完成的分析資料集（其中已包含 ineq_inc）
df <- read.csv(data_file, header = TRUE)

# 直接使用已整合完成的資料集
# 不需要再額外合併 ineq_long

df_q3 <- df %>%
  filter(
    !is.na(suicide_rate),
    !is.na(life_eval),
    !is.na(WB_WDI_NY_GDP_PCAP_PP_KD),
    !is.na(ineq_inc)
  ) %>%
  mutate(
    log_gdp          = log(WB_WDI_NY_GDP_PCAP_PP_KD),
    z_log_gdp        = as.numeric(scale(log_gdp)),
    z_ineq           = as.numeric(scale(ineq_inc)),
    z_life_eval      = as.numeric(scale(life_eval)),
    z_unemp          = as.numeric(scale(WB_WDI_SL_UEM_TOTL_ZS)),
    ineq_group       = ifelse(
      ineq_inc >= median(ineq_inc),
      "High_Ineq", "Low_Ineq"
    ),
    high_suicide     = ifelse(
      suicide_rate > median(suicide_rate), 1, 0
    ),
    high_suicide_fac = factor(
      high_suicide,
      levels = c(0, 1),
      labels = c("Low", "High")
    )
  )

cat("Q3 有效樣本數:", nrow(df_q3), "筆 | 涵蓋國家數:", n_distinct(df_q3$iso3),
    "| 所得不平等中位數:", round(median(df_q3$ineq_inc), 2), "%\n")

#### Q3-1 GLM 交互作用模型 
m_ols_q3 <- lm(suicide_rate ~ z_log_gdp * z_ineq, data = df_q3)
m_glm_q3 <- glm(suicide_rate ~ z_log_gdp * z_ineq,
                data = df_q3,
                family = Gamma(link = "log"))

# 比較 AIC 與偏差解釋率
AIC(m_ols_q3, m_glm_q3)
summary(m_glm_q3)
cat("Q3 GLM Deviance Explained:", round(1 - (m_glm_q3$deviance / m_glm_q3$null.deviance), 4), "\n")
exp(cbind(Rate_Ratio = coef(m_glm_q3), confint(m_glm_q3)))

# 控制主觀幸福感、失業率、年份固定效應的模型
m_glm_q3_ctrl <- glm(suicide_rate ~ z_log_gdp * z_ineq + z_life_eval + z_unemp + factor(year),
                     data = df_q3,
                     family = Gamma(link = "log"))
summary(m_glm_q3_ctrl)

# 分別看「低貧富差距組」與「高貧富差距組」內，GDP 與自殺率的關係
summary(glm(suicide_rate ~ z_log_gdp, data = filter(df_q3, ineq_group == "Low_Ineq"),  family = Gamma(link = "log")))
summary(glm(suicide_rate ~ z_log_gdp, data = filter(df_q3, ineq_group == "High_Ineq"), family = Gamma(link = "log")))


#### Q3-2 Decision Tree (按國家 iso3 做 80/20 分組切分）
set.seed(42)
q3_countries <- unique(df_q3$iso3)
train_c_q3   <- sample(q3_countries, size = floor(0.8 * length(q3_countries)))

train_q3 <- df_q3 %>% filter(iso3 %in% train_c_q3)
test_q3  <- df_q3 %>% filter(!iso3 %in% train_c_q3)

dt_q3 <- rpart(
  high_suicide_fac ~ WB_WDI_NY_GDP_PCAP_PP_KD + ineq_inc,
  data = train_q3,
  method = "class",
  control = rpart.control(maxdepth = 3, minbucket = 20, cp = 0.01)
)

print(dt_q3)
round(prop.table(dt_q3$variable.importance) * 100, 2)
png(file.path(output_dir, "Q3_decision_tree.png"), width = 1800, height = 1200, res = 200)
rpart.plot(dt_q3, type = 4, extra = 104,
           main = "Q3 Decision Tree: GDP & Income Inequality on High Suicide (>7.9/100k)")
dev.off()

dt_q3_prob <- predict(dt_q3, newdata = test_q3, type = "prob")[, "High"]
dt_q3_pred <- predict(dt_q3, newdata = test_q3, type = "class")
cat("Q3 Decision Tree 測試集 AUROC:", round(auc(roc(test_q3$high_suicide, dt_q3_prob, quiet = TRUE)), 4),
    "| Accuracy:", round(mean(dt_q3_pred == test_q3$high_suicide_fac), 4), "\n")

##### Q3-3 Logistic Classification
lr_q3 <- glm(high_suicide ~ z_log_gdp * z_ineq,
             data = train_q3,
             family = binomial(link = "logit"))
summary(lr_q3)
exp(cbind(OR = coef(lr_q3), confint(lr_q3)))

lr_q3_prob <- predict(lr_q3, newdata = test_q3, type = "response")
lr_q3_pred <- ifelse(lr_q3_prob > 0.5, 1, 0)
cat("Q3 Logistic Reg  測試集 AUROC:", round(auc(roc(test_q3$high_suicide, lr_q3_prob, quiet = TRUE)), 4),
    "| Accuracy:", round(mean(lr_q3_pred == test_q3$high_suicide), 4), "\n")


#############################################################
#### Q3-4 敏感度分析，納入「逐年變化率」

# 建立包含年度變化率的資料集 df_q3_v2
df_q3_v2 <- df_q3 %>%
  arrange(iso3, year) %>%
  group_by(iso3) %>%
  mutate(
    # GDP 年成長率 (%)、所得不平等年度差值、自殺率年度差值
    gdp_growth = (WB_WDI_NY_GDP_PCAP_PP_KD - lag(WB_WDI_NY_GDP_PCAP_PP_KD)) /
      lag(WB_WDI_NY_GDP_PCAP_PP_KD) * 100,
    d_ineq     = ineq_inc - lag(ineq_inc),
    d_suicide  = suicide_rate - lag(suicide_rate)
  ) %>%
  ungroup() %>%
  filter(
    !is.na(gdp_growth),
    !is.na(d_ineq),
    !is.na(d_suicide)
  ) %>%
  mutate(
    z_log_gdp    = as.numeric(scale(log(WB_WDI_NY_GDP_PCAP_PP_KD))),
    z_ineq       = as.numeric(scale(ineq_inc)),
    z_gdp_growth = as.numeric(scale(gdp_growth)),
    z_d_ineq     = as.numeric(scale(d_ineq)),
    # 一樣用原本 Q3 的中位數切分 (確保跟主模型公平比較)
    high_suicide = ifelse(suicide_rate > median(df_q3$suicide_rate), 1, 0)
  )

cat("Q3 敏感度分析有效樣本數:", nrow(df_q3_v2), "筆 | 涵蓋國家數:", n_distinct(df_q3_v2$iso3), "\n")

# Gamma GLM：原交互作用模型 + 控制變化率與年份固定效應
m_glm_q3_sens <- glm(
  suicide_rate ~ z_log_gdp * z_ineq + z_gdp_growth + z_d_ineq + factor(year),
  data = df_q3_v2,
  family = Gamma(link = "log")
)
summary(m_glm_q3_sens)
exp(cbind(Rate_Ratio = coef(m_glm_q3_sens), confint(m_glm_q3_sens)))

# 純變化對變化 OLS (檢驗十年內的變動方向)
m_lm_q3_change <- lm(
  d_suicide ~ z_gdp_growth * z_d_ineq + factor(year),
  data = df_q3_v2
)
summary(m_lm_q3_change)

# Logistic Regression 敏感度分析（用同一個 80/20 國家切分 train_c_q3）
train_q3_v2 <- df_q3_v2 %>% filter(iso3 %in% train_c_q3)
test_q3_v2  <- df_q3_v2 %>% filter(!iso3 %in% train_c_q3)

lr_q3_sens <- glm(
  high_suicide ~ z_log_gdp * z_ineq + z_gdp_growth + z_d_ineq,
  data = train_q3_v2,
  family = binomial(link = "logit")
)
summary(lr_q3_sens)
exp(cbind(OR = coef(lr_q3_sens), confint(lr_q3_sens)))

lr_q3_sens_prob <- predict(lr_q3_sens, newdata = test_q3_v2, type = "response")
lr_q3_sens_pred <- ifelse(lr_q3_sens_prob > 0.5, 1, 0)

auc_q3_sens <- auc(roc(test_q3_v2$high_suicide, lr_q3_sens_prob, quiet = TRUE))
acc_q3_sens <- mean(lr_q3_sens_pred == test_q3_v2$high_suicide)
cat("Q3 Sensitivity Logistic Reg 測試集 AUROC:", round(auc_q3_sens, 4),
    "| Accuracy:", round(acc_q3_sens, 4), "\n")

# Output folder for generated files: output/ (relative to this R script)
