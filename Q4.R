#問題四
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
##Q4
# 1. 載入套件
library(dplyr)
library(rpart)
library(rpart.plot)
library(pROC)

# 讀取已整合完成的分析資料集
df <- read.csv(data_file, header = TRUE)

# 篩選所需完整樣本（social_support 僅在 2019–2021 有值，共 432 筆、146 個國家）
df_q4 <- df %>%
  filter(!is.na(suicide_rate),
         !is.na(WB_WDI_NY_GDP_PCAP_PP_KD),
         !is.na(social_support)) %>%
  mutate(
    log_gdp     = log(WB_WDI_NY_GDP_PCAP_PP_KD),
    z_log_gdp   = as.numeric(scale(log_gdp)),
    z_ss        = as.numeric(scale(social_support)),
    z_life_eval = as.numeric(scale(life_eval)),
    z_unemp     = as.numeric(scale(WB_WDI_SL_UEM_TOTL_ZS)),
    # 依中位數切分高/低社會支持與高/低自殺負擔
    ss_group         = ifelse(social_support >= median(social_support), "High_SS", "Low_SS"),
    high_suicide     = ifelse(suicide_rate > median(suicide_rate), 1, 0),
    high_suicide_fac = factor(high_suicide, levels = c(0, 1), labels = c("Low", "High"))
  )

cat("Q4 有效樣本數:", nrow(df_q4), "筆 | 涵蓋國家數:", n_distinct(df_q4$iso3),
    "| 年份:", paste(sort(unique(df_q4$year)), collapse = ", "), "\n")

### Q4-1 GLM 交互作用模型 

m_ols_q4 <- lm(suicide_rate ~ z_log_gdp * z_ss, data = df_q4)
m_glm_q4 <- glm(suicide_rate ~ z_log_gdp * z_ss,
                data = df_q4,
                family = Gamma(link = "log"))

# 比較 AIC
AIC(m_ols_q4, m_glm_q4)

# 查看 GLM 交互作用係數與偏差解釋率
summary(m_glm_q4)
cat("Q4 GLM Deviance Explained:", round(1 - (m_glm_q4$deviance / m_glm_q4$null.deviance), 4), "\n")
exp(cbind(Rate_Ratio = coef(m_glm_q4), confint(m_glm_q4)))

# 加入控制變數（主觀幸福感、失業率、年份固定效應）
m_glm_q4_ctrl <- glm(suicide_rate ~ z_log_gdp * z_ss + z_life_eval + z_unemp + factor(year),
                     data = df_q4,
                     family = Gamma(link = "log"))
summary(m_glm_q4_ctrl)

# 分別看「低社會支持組」與「高社會支持組」內，GDP 與自殺率的關係
summary(glm(suicide_rate ~ z_log_gdp, data = filter(df_q4, ss_group == "Low_SS"),  family = Gamma(link = "log")))
summary(glm(suicide_rate ~ z_log_gdp, data = filter(df_q4, ss_group == "High_SS"), family = Gamma(link = "log")))


#### Q4-2 Decision Tree（按國家 iso3 做 80/20 分組切分）
set.seed(42)
q4_countries <- unique(df_q4$iso3)
train_c_q4   <- sample(q4_countries, size = floor(0.8 * length(q4_countries)))

train_q4 <- df_q4 %>% filter(iso3 %in% train_c_q4)
test_q4  <- df_q4 %>% filter(!iso3 %in% train_c_q4)

# 決策樹模型
dt_q4 <- rpart(
  high_suicide_fac ~ WB_WDI_NY_GDP_PCAP_PP_KD + social_support,
  data = train_q4,
  method = "class",
  control = rpart.control(maxdepth = 3, minbucket = 15, cp = 0.01)
)

print(dt_q4)
round(prop.table(dt_q4$variable.importance) * 100, 2)
png(file.path(output_dir, "Q4_decision_tree.png"), width = 1800, height = 1200, res = 200)
rpart.plot(dt_q4, type = 4, extra = 104,
           main = "Q4 Decision Tree: GDP & Social Support on High Suicide (>7.9/100k)")
dev.off()

dt_q4_prob <- predict(dt_q4, newdata = test_q4, type = "prob")[, "High"]
dt_q4_pred <- predict(dt_q4, newdata = test_q4, type = "class")
cat("Q4 Decision Tree 測試集 AUROC:", round(auc(roc(test_q4$high_suicide, dt_q4_prob, quiet = TRUE)), 4),
    "| Accuracy:", round(mean(dt_q4_pred == test_q4$high_suicide_fac), 4), "\n")

###Q4-3 Logistic Regression 
lr_q4 <- glm(high_suicide ~ z_log_gdp * z_ss,
             data = train_q4,
             family = binomial(link = "logit"))
summary(lr_q4)
exp(cbind(OR = coef(lr_q4), confint(lr_q4)))

lr_q4_prob <- predict(lr_q4, newdata = test_q4, type = "response")
lr_q4_pred <- ifelse(lr_q4_prob > 0.5, 1, 0)
cat("Q4 Logistic Reg  測試集 AUROC:", round(auc(roc(test_q4$high_suicide, lr_q4_prob, quiet = TRUE)), 4),
    "| Accuracy:", round(mean(lr_q4_pred == test_q4$high_suicide), 4), "\n")

#############################################################
#### Q4-4 敏感度分析，納入「逐年變化率

# 建立包含年度變化率的資料集 df_q4_v2
df_q4_v2 <- df_q4 %>%
  arrange(iso3, year) %>%
  group_by(iso3) %>%
  mutate(
    # GDP 年成長率 (%)、社會支持年度差值、自殺率年度差值
    gdp_growth = (WB_WDI_NY_GDP_PCAP_PP_KD - lag(WB_WDI_NY_GDP_PCAP_PP_KD)) /
      lag(WB_WDI_NY_GDP_PCAP_PP_KD) * 100,
    d_social   = social_support - lag(social_support),
    d_suicide  = suicide_rate - lag(suicide_rate)
  ) %>%
  ungroup() %>%
  filter(
    !is.na(gdp_growth),
    !is.na(d_social),
    !is.na(d_suicide)
  ) %>%
  mutate(
    z_log_gdp    = as.numeric(scale(log(WB_WDI_NY_GDP_PCAP_PP_KD))),
    z_ss         = as.numeric(scale(social_support)),
    z_gdp_growth = as.numeric(scale(gdp_growth)),
    z_d_social   = as.numeric(scale(d_social)),
    # 用原本 Q4 的中位數切分 (確保跟主模型公平比較)
    high_suicide = ifelse(suicide_rate > median(df_q4$suicide_rate), 1, 0)
  )

cat("Q4 敏感度分析有效樣本數:", nrow(df_q4_v2), "筆 | 涵蓋國家數:", n_distinct(df_q4_v2$iso3),
    "| 年份:", paste(sort(unique(df_q4_v2$year)), collapse = ", "), "\n")

# Gamma GLM：原交互作用模型 + 控制變化率與年份固定效應
m_glm_q4_sens <- glm(
  suicide_rate ~ z_log_gdp * z_ss + z_gdp_growth + z_d_social + factor(year),
  data = df_q4_v2,
  family = Gamma(link = "log")
)
summary(m_glm_q4_sens)
exp(cbind(Rate_Ratio = coef(m_glm_q4_sens), confint(m_glm_q4_sens)))

# 純變化對變化 OLS (檢驗短期內的變動方向)
m_lm_q4_change <- lm(
  d_suicide ~ z_gdp_growth * z_d_social + factor(year),
  data = df_q4_v2
)
summary(m_lm_q4_change)

# Logistic Regression 敏感度分析（用同一個 80/20 國家切分 train_c_q4）
train_q4_v2 <- df_q4_v2 %>% filter(iso3 %in% train_c_q4)
test_q4_v2  <- df_q4_v2 %>% filter(!iso3 %in% train_c_q4)

lr_q4_sens <- glm(
  high_suicide ~ z_log_gdp * z_ss + z_gdp_growth + z_d_social,
  data = train_q4_v2,
  family = binomial(link = "logit")
)
summary(lr_q4_sens)
exp(cbind(OR = coef(lr_q4_sens), confint(lr_q4_sens)))

lr_q4_sens_prob <- predict(lr_q4_sens, newdata = test_q4_v2, type = "response")
lr_q4_sens_pred <- ifelse(lr_q4_sens_prob > 0.5, 1, 0)

auc_q4_sens <- auc(roc(test_q4_v2$high_suicide, lr_q4_sens_prob, quiet = TRUE))
acc_q4_sens <- mean(lr_q4_sens_pred == test_q4_v2$high_suicide)
cat("Q4 Sensitivity Logistic Reg 測試集 AUROC:", round(auc_q4_sens, 4),
    "| Accuracy:", round(acc_q4_sens, 4), "\n")

# Output folder for generated files: output/ (relative to this R script)
