#問題二
#######Q2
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
# Q2-1 GlM
# 載入套件與讀取資料
library(dplyr)
df <- read.csv(data_file, header = TRUE)

# 篩選所需完整樣本（共 1,332 筆、157 個國家；suicide_rate 皆 > 0，故可直接跑 Gamma GLM）
df_q2 <- df %>%
  filter(!is.na(suicide_rate),
         !is.na(life_eval),
         !is.na(WB_WDI_NY_GDP_PCAP_PP_KD)) %>%
  mutate(
    log_gdp = log(WB_WDI_NY_GDP_PCAP_PP_KD),
    # Z-score 標準化（平均數=0, 標準差=1），讓兩個指標站在同一個起跑點比較影響力
    z_life_eval = as.numeric(scale(life_eval)),
    z_log_gdp   = as.numeric(scale(log_gdp)),
    z_unemp     = as.numeric(scale(WB_WDI_SL_UEM_TOTL_ZS))
  )

cat("Q2 有效樣本數:", nrow(df_q2), "筆 | 涵蓋國家數:", n_distinct(df_q2$iso3), "\n")

#### Observe rate of change for each variable
library(dplyr)

df_q2_v2 <- df_q2 %>%
  arrange(iso3, year) %>%
  group_by(iso3) %>%
  mutate(
    # GDP 年成長率 (%)，與 log GDP 差值
    gdp_growth  = (WB_WDI_NY_GDP_PCAP_PP_KD - lag(WB_WDI_NY_GDP_PCAP_PP_KD)) /
      lag(WB_WDI_NY_GDP_PCAP_PP_KD) * 100,
    d_log_gdp   = log(WB_WDI_NY_GDP_PCAP_PP_KD) - lag(log(WB_WDI_NY_GDP_PCAP_PP_KD)),
    # 幸福感與自殺率的年度差值
    d_life_eval = life_eval - lag(life_eval),
    d_suicide   = suicide_rate - lag(suicide_rate)
  ) %>%
  ungroup() %>%
  filter(
    !is.na(suicide_rate),
    !is.na(life_eval),
    !is.na(WB_WDI_NY_GDP_PCAP_PP_KD),
    !is.na(gdp_growth),
    !is.na(d_life_eval)
  ) %>%
  mutate(
    z_log_gdp    = as.numeric(scale(log(WB_WDI_NY_GDP_PCAP_PP_KD))),
    z_life_eval  = as.numeric(scale(life_eval)),
    z_gdp_growth = as.numeric(scale(gdp_growth)),
    z_d_life     = as.numeric(scale(d_life_eval))
  )

# 比較 OLS ＆ GLM
m_ols <- lm(suicide_rate ~ z_life_eval + z_log_gdp, data = df_q2)
m_glm <- glm(suicide_rate ~ z_life_eval + z_log_gdp,
             data = df_q2,
             family = Gamma(link = "log"))

# 比較看看AIC（越低代表模型擬合度越好）
AIC(m_ols, m_glm)

# 查看 GLM 係數、p 值與偏差解釋率 (代表模型解釋了多少資料的變異)
summary(m_glm)
dev_explained <- 1 - (m_glm$deviance / m_glm$null.deviance)
cat("GLM Deviance Explained:", round(dev_explained, 4), "\n")

# 將 GLM 的 log 係數轉成「exp(beta)」以更好解讀
exp(cbind(Rate_Ratio = coef(m_glm), confint(m_glm)))



# 單獨看「主觀幸福感」& 單獨看「客觀財富」誰的解釋力高
glm_swb_only <- glm(suicide_rate ~ z_life_eval, data = df_q2, family = Gamma(link = "log"))
glm_gdp_only <- glm(suicide_rate ~ z_log_gdp,   data = df_q2, family = Gamma(link = "log"))

cat("單看 Life Eval -> AIC:", round(AIC(glm_swb_only), 2),
    "| Deviance Explained:", round(1 - glm_swb_only$deviance / glm_swb_only$null.deviance, 4), "\n")
cat("單看 Log GDP   -> AIC:", round(AIC(glm_gdp_only), 2),
    "| Deviance Explained:", round(1 - glm_gdp_only$deviance / glm_gdp_only$null.deviance, 4), "\n")

# 加入「失業率」與「年份固定」控制干擾
m_glm_ctrl <- glm(suicide_rate ~ z_life_eval + z_log_gdp + z_unemp + factor(year),
                  data = df_q2,
                  family = Gamma(link = "log"))
summary(m_glm_ctrl)

### GLM model after adjusting for rate of change
# 原模型 + 控制變化率與年份固定效應 (看原本的水準效應有沒有變化)
m_glm_q2_sens <- glm(
  suicide_rate ~ z_log_gdp + z_life_eval + z_gdp_growth + z_d_life + factor(year),
  data = df_q2_v2,
  family = Gamma(link = "log")
)
summary(m_glm_q2_sens)
exp(coef(m_glm_q2_sens))   

# 純變化對變化模型 (檢驗十年內的變動方向，因為 d_suicide 有正有負，所以改用 lm)
m_lm_q2_change <- lm(
  d_suicide ~ z_gdp_growth + z_d_life + factor(year),
  data = df_q2_v2
)
summary(m_lm_q2_change)
############################################################################################

#Q2-2 Decision Tree & Logistic
# 載入套件
install.packages(c("rpart", "rpart.plot", "pROC"))
library(dplyr)
library(rpart)
library(rpart.plot)
library(pROC)

# 建立二元結果變數（依中位數 7.80 切分高/低自殺死亡率）
df_q2_cls <- df %>%
  filter(!is.na(suicide_rate),
         !is.na(life_eval),
         !is.na(WB_WDI_NY_GDP_PCAP_PP_KD)) %>%
  mutate(
    high_suicide = ifelse(suicide_rate > median(suicide_rate), 1, 0),
    high_suicide_fac = factor(high_suicide, levels = c(0, 1), labels = c("Low", "High")),
    log_gdp = log(WB_WDI_NY_GDP_PCAP_PP_KD),
    z_life_eval = as.numeric(scale(life_eval)),
    z_log_gdp   = as.numeric(scale(log_gdp))
  )

# 按國家 (iso3) 進行 80/20 分組切分，避免數據洩漏
set.seed(42)
all_countries <- unique(df_q2_cls$iso3)
train_countries <- sample(all_countries, size = floor(0.8 * length(all_countries)))

train_data <- df_q2_cls %>% filter(iso3 %in% train_countries)
test_data  <- df_q2_cls %>% filter(!iso3 %in% train_countries)

cat("訓練集筆數:", nrow(train_data), "(", length(train_countries), "國) |",
    "測試集筆數:", nrow(test_data), "(", n_distinct(test_data$iso3), "國)\n")

# 建立決策樹模型 (限制最大深度 maxdepth = 3 避免過擬合)
dt_model <- rpart(
  high_suicide_fac ~ life_eval + WB_WDI_NY_GDP_PCAP_PP_KD,
  data = train_data,
  method = "class",
  control = rpart.control(maxdepth = 3, minbucket = 20, cp = 0.01)
)

# 查看決策樹中每個變數對分類的貢獻佔比(百分比)
print(dt_model)
dt_model$variable.importance
round(prop.table(dt_model$variable.importance) * 100, 2) 

# 繪製決策樹圖表
png(file.path(output_dir, "Q2_decision_tree.png"), width = 1800, height = 1200, res = 200)
rpart.plot(dt_model, type = 4, extra = 104,
           main = "Decision Tree: Predicting High Suicide Mortality (>7.8/100k)")
dev.off()

# 在測試集上評估決策樹表現 (AUROC 與 Accuracy)
dt_prob <- predict(dt_model, newdata = test_data, type = "prob")[, "High"]
dt_pred <- predict(dt_model, newdata = test_data, type = "class")

dt_auc <- auc(roc(test_data$high_suicide, dt_prob, quiet = TRUE))
dt_acc <- mean(dt_pred == test_data$high_suicide_fac)
cat("Decision Tree 測試集 AUROC:", round(dt_auc, 4), "| Accuracy:", round(dt_acc, 4), "\n")



##### Q2-3 Logistic Regression（產出 Odds Ratio 與 AUROC 對比）
lr_model <- glm(high_suicide ~ z_life_eval + z_log_gdp,
                data = train_data,
                family = binomial(link = "logit"))

summary(lr_model)
exp(cbind(OR = coef(lr_model), confint(lr_model))) # 計算 Odds Ratio 與 95% CI

lr_prob <- predict(lr_model, newdata = test_data, type = "response")
lr_pred <- ifelse(lr_prob > 0.5, 1, 0)

lr_auc <- auc(roc(test_data$high_suicide, lr_prob, quiet = TRUE))
lr_acc <- mean(lr_pred == test_data$high_suicide)
cat("Logistic Reg  測試集 AUROC:", round(lr_auc, 4), "| Accuracy:", round(lr_acc, 4), "\n")

###加入變化率後，觀察看過的新國家預測力有沒有變好
# Add the binary outcome to df_q2_v2 (using the same 7.80 median cutoff) and split using 
# the exact same train/ test countries
df_q2_v2_cls <- df_q2_v2 %>%
  mutate(
    high_suicide = ifelse(suicide_rate > median(df_q2_cls$suicide_rate), 1, 0)
  )

train_q2_v2 <- df_q2_v2_cls %>% filter(iso3 %in% train_countries)
test_q2_v2  <- df_q2_v2_cls %>% filter(!iso3 %in% train_countries)

# Sensitivity logistic regression and check AUROC / Accuracy
m_logit_q2_sens <- glm(
  high_suicide ~ z_log_gdp + z_life_eval + z_gdp_growth + z_d_life,
  data = train_q2_v2,
  family = binomial
)
summary(m_logit_q2_sens)

prob_sens <- predict(m_logit_q2_sens, newdata = test_q2_v2, type = "response")
pred_sens <- ifelse(prob_sens > 0.5, 1, 0)

auc_sens <- auc(roc(test_q2_v2$high_suicide, prob_sens, quiet = TRUE))
acc_sens <- mean(pred_sens == test_q2_v2$high_suicide)
cat("Sensitivity Logistic Reg AUROC:", round(auc_sens, 4), "| Accuracy:", round(acc_sens, 4), "\n")

# Output folder for generated files: output/ (relative to this R script)
