# 資料處理篇
# 本資料夾已提供整合完成的分析資料集 complete_sample_2012_2021.csv。
# 因此此檔案不再重新讀取 HDR、WHO、WHR、WDI 原始檔，而是直接載入最終資料集。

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
library(tidyverse)

df <- read_csv(data_file, show_col_types = FALSE)

# 基本資料檢查
cat("資料筆數：", nrow(df), "\n")
cat("國家數：", n_distinct(df$iso3), "\n")
cat("年份範圍：", min(df$year, na.rm = TRUE), "-", max(df$year, na.rm = TRUE), "\n")

# 如需後續分析，可直接使用 df。


# Output folder for generated files: output/ (relative to this R script)
