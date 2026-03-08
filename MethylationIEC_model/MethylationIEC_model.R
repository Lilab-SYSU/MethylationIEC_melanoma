library(glmnet)
library(openxlsx)
library(tidyverse)
library(survival)
library(survminer)
library(ggplot2)
library(data.table)
library(e1071)
library(kernlab)
library(caret)


# 预处理 ---------------------------------------------------------------------


setwd("D:/R Studio/A师兄文章/20251110")
gse181781 <- as.data.frame(fread('data/Test/GSE181781_Immunotherapy_methylation_beta_value_normal.csv.gz'))
gse175699 <- as.data.frame(fread('data/Test/GSE175699_beta_values.csv.gz'))
gseNSLC <- as.data.frame(fread('data/Test/NSLC_beta.csv.gz'))


raw_data <- read.xlsx('data/Train/DMP_promoter_overlap_Diffgenes_Beta_value.xlsx')
raw_data <- raw_data %>% column_to_rownames(var = 'Features')
raw_data <- as.data.frame(t(raw_data))


features <- colnames(raw_data)
raw_data$sample <- rownames(raw_data)


values <- read.xlsx('data/Train/Exhaustion_TEX_immune_cells_cytokine_v1.xlsimmue_score_NMF.xlsx')
values <- values %>% column_to_rownames(var = 'Signature')
values <- as.data.frame(t(values))
values$sample <- rownames(values)
values_name <- colnames(values)

identical(raw_data$sample, values$sample)
merged_data <- merge(raw_data, values, by = 'sample')
merged_data <- as.data.frame(column_to_rownames(merged_data,var = 'sample'))

x <- as.matrix(merged_data[,features])


# dir.create('支持向量机')
setwd('支持向量机')

if(F){
  for (i in 1:16) {
    dir.create(paste0('label',as.character(i)))
  }
}


i <- 14

label <- values_name[i]
y <- as.matrix(merged_data[,label])


# 特征筛选 --------------------------------------------------------------------

# 选择哪种策略，就把F改成T
#### 策略1：只用lasso  ####
if(T){
  fit <- glmnet(x,y,family = 'gaussian',alpha = 1,nlambda = 100)
  plot(fit,xvar="lambda",label = T)
  
  set.seed(1234)
  cv.fit <- cv.glmnet(x,y,family = 'gaussian',alpha = 1,nfolds = 10)
  plot(cv.fit)
  cv.fit.coef<- coef(cv.fit, s="lambda.min")
  test <- as.matrix(cv.fit.coef)
  table(test) 
  saveRDS(cv.fit,file = paste0('label',as.character(i),'/lasso_model.rds'))
  
  features_sel <- rownames(test)[test!=0];features_sel
  features_final <- features_sel[-1]
  write.csv(features_final,file = paste0('label',as.character(i),'/features_final.csv'),quote = F)
  
  
}



#### 策略2：3种都用 ####
if(F){
  
  ##### lasso #####
  
  
  fit <- glmnet(x,y,family = 'gaussian',alpha = 1,nlambda = 100)
  plot(fit,xvar="lambda",label = T)
  
  set.seed(1234)
  cv.fit <- cv.glmnet(x,y,family = 'gaussian',alpha = 1,nfolds = 10)
  plot(cv.fit)
  cv.fit.coef<- coef(cv.fit, s="lambda.min")
  test <- as.matrix(cv.fit.coef)
  table(test) 
  features_sel <- rownames(test)[test!=0];features_sel
  features_sel <- features_sel[-1]
  
  saveRDS(cv.fit,file = paste0('label',as.character(i),'/lasso_model.rds'))
  
  ##### svm-rfe #####
  
  library(caret)
  test.x <- x
  test.y <- as.vector(y)
  ctrl <- rfeControl(functions = caretFuncs, method = "cv", number = 5)
  size = c(seq(from = 10,to = 100, by = 20), seq(from = 200,to=800,by=100))
  set.seed(1234)
  svmProfile <- rfe(x = test.x, y = test.y, 
                    sizes = size,
                    rfeControl = ctrl,
                    method = "svmLinear")
  print(svmProfile)
  ggplot(data = svmProfile,metric = 'RMSE')+theme_bw()
  svmrfe_result <- data.frame(symbol = predictors(svmProfile))
  features_svmrfe <- svmrfe_result$symbol
  intersect(svmrfe_result$symbol, features_sel)
  
  saveRDS(svmProfile,file = paste0('label',as.character(i),'/svm-rfe_model.rds'))
  
  ##### boruta #####
  
  library(Boruta)
  #test.x <- x[,1:20]
  test.y <- as.vector(y)
  
  set.seed(1234)
  boruta_reg <- Boruta(
    x = x,  # 特征矩阵
    y = test.y,                            # 目标变量（连续型）
    doTrace = 2,                         # 打印日志（0-3）
    ntree = 500,                         # 每轮随机森林的树数
    maxRuns = 100                       # 最大迭代次数
  )
  plotImpHistory(boruta_reg)
  features_boruta <- getSelectedAttributes(boruta_reg)
  features_final <- intersect(features_boruta, intersect(features_sel,features_svmrfe));features_final
  #"cg06983746" "cg14311559" "cg25015585" "cg13703437" "cg09596958" "cg06787669"
  
  saveRDS(boruta_reg,file = paste0('label',as.character(i),'/boruta_model.rds'))
}



# 建模 ----------------------------------------------------------------------

features_final <- read.csv(file = paste0('label',as.character(i),'/features_final.csv'),row.names = 1)
features_final <- features_final$x;features_final

##### 检查位点是否在所有验证集都存在 #####

common_features <- intersect(intersect(gse181781$CpG, gse175699$V1), gseNSLC$V1)
features_final <- intersect(features_final, common_features)




##### SVM #####
library(e1071)
library(caret)

train_df <- merged_data[,c(features_final,label)]

X_train <- as.data.frame(train_df[,features_final])
preprocess_params <- preProcess(X_train, method = c("center", "scale"))
X_train_scaled <- predict(preprocess_params, X_train)

y_train <- train_df[,label]

# 创建评估函数
evaluate_model <- function(actual, predicted) {
  mse <- mean((actual - predicted)^2)
  rmse <- sqrt(mse)
  r_squared <- cor(actual, predicted)^2
  
  output_train <- c(
    "训练集性能:",
    paste0("MSE = ", round(mse, 8)),
    paste0("RMSE = ", round(rmse, 8)),
    paste0("R² = ", round(r_squared, 8))
  );output_train
  
  writeLines(output_train, paste0("label",as.character(i),"/train_model_performance.txt"))
  
}

if(T){  #默认参数
  model <- svm(x = X_train_scaled, 
               y = y_train,
               type = "eps-regression",  # 回归类型
               kernel = "polynomial")         # 径向基核函数
  y_train_pred <- predict(model, X_train_scaled)
  
  evaluate_model(y_train, y_train_pred)
  save(model,file = paste0("label",as.character(i),"/svm_result_model.rdata"))
}
if(F){  #调优（不如不调）
  
  # 进行随机搜索
  set.seed(123)
  tune_result_random <- tune.svm(
    x = X_train_scaled,
    y = y_train,
    type = "eps-regression",
    kernel = "polynomial",
    degree = 2:5,
    gamma = c(0.01,0.02,0.03,0.04,0.05),
    coef0 = seq(0, 3, by = 0.5),
    cost = 10^(-1:3),
    epsilon = c(0.01, 0.05, 0.1, 0.2, 0.3),
    tunecontrol = tune.control(
      cross = 5,
      sampling = "fix",      # 固定数量组合
      nrepeat = 1,
      best.model = TRUE,
      performances = TRUE,
      random = TRUE,         # 启用随机搜索
      nboot = 100             # 随机尝试100个组合
    )
  )
  model <- tune_result_random$best.model
  y_train_pred <- predict(model, X_train_scaled)
  
  evaluate_model(y_train, y_train_pred)
  save(model,file = paste0("label",as.character(i),"/svm_result_model.rdata'"))
}


# 中位数 ---------------------------------------------------------------------


if(T){
  ##### GSE181781 #####
  
  df_181781 <- gse181781 %>% filter(CpG %in% features_final)
  rownames(df_181781) <- df_181781$CpG
  df_181781 <- df_181781[,-1]
  df_181781 <- as.data.frame(t(df_181781))
  predictions_181781 <- predict(model,df_181781)
  
  df_181781 <- as.data.frame(df_181781)
  df_181781$predictions <- predictions_181781
  df_181781$Sample <- rownames(df_181781)
  cli_181781 <- read.xlsx('../data/Test/GSE181781_melanoma_immunotherapy_methylationIEC_socres_PD1_phendata.xlsx')
  cli_181781_sel <- cli_181781 %>% 
    select(Sample,PFS_months = `PFS..months.`, PFS_status = Progressed,Score_Predict) %>% 
    mutate(PFS_status = ifelse(PFS_status == 'Yes',1,0))
  
  merge_181781 <- merge(df_181781, cli_181781_sel, by = 'Sample')
  merge_181781$group <- ifelse(merge_181781$predictions > median(merge_181781$predictions),'High','Low')
  survfit_181781 <- survfit(Surv(merge_181781$PFS_months, merge_181781$PFS_status)~group,data = merge_181781)
  p1 <- ggsurvplot(survfit_181781,data = merge_181781,title = 'gse181781',
                   pval = T,risk.table = T)
  parg1 <- arrange_ggsurvplots(list(p1),print = F,ncol = 1,nrow = 1)
  ggsave(filename = paste0('label',as.character(i),'/181781_survplot',as.character(i),'.pdf'),parg1,width = 6,height = 6)
  
  ##### GSE175699 #####
  
  df_175699 <- gse175699 %>% filter(V1 %in% features_final)
  rownames(df_175699) <- df_175699$V1
  df_175699 <- df_175699[,-1]
  df_175699 <- as.data.frame(t(df_175699))
  predictions_175699 <- predict(model,df_175699)
  
  df_175699 <- as.data.frame(df_175699)
  df_175699$predictions <- predictions_175699
  df_175699$Sample <- rownames(df_175699)
  cli_175699 <- read.csv('../data/Test/GSE175699_methylationIEC.csv')
  cli_175699_sel <- cli_175699 %>% 
    select(Sample = `Patient.ID`,status = `ICI.response..DC.disease.control..PD.progressive.disease..UNK.unknown.`, time = `Overall.treatment.ICI..days.`) %>% 
    mutate(status = ifelse(status == 'PD',1,0))
  
  merge_175699 <- merge(df_175699, cli_175699_sel, by = 'Sample')
  merge_175699$group <- ifelse(merge_175699$predictions > median(merge_175699$predictions),'High','Low')
  survfit_175699 <- survfit(Surv(merge_175699$time, merge_175699$status)~group,data = merge_175699)
  p2 <- ggsurvplot(survfit_175699,data = merge_175699,title = 'gse175699',
                   pval = T,risk.table = T)
  parg2 <- arrange_ggsurvplots(list(p2),print = F,ncol = 1,nrow = 1)
  ggsave(filename = paste0('label',as.character(i),'/175699_survplot',as.character(i),'.pdf'),parg2,width = 6,height = 6)
  
  
  ##### NSLC #####
  
  df_NSLC <- gseNSLC %>% filter(V1 %in% features_final)
  rownames(df_NSLC) <- df_NSLC$V1
  df_NSLC <- df_NSLC[,-1]
  df_NSLC <- as.data.frame(t(df_NSLC))
  predictions_NSLC <- predict(model,df_NSLC)
  
  df_NSLC <- as.data.frame(df_NSLC)
  df_NSLC$predictions <- predictions_NSLC
  df_NSLC$Sample <- rownames(df_NSLC)
  cli_NSLC <- read.xlsx('../data/Test/clinical_NSCLC.xlsx',sheet = 1)
  cli_NSLC <- cli_NSLC[order(cli_NSLC$Patient.ID,decreasing = F),]
  cli_NSLC_sel <- cli_NSLC %>% 
    mutate(Sample = df_NSLC$Sample) %>% 
    select(Sample,Patient.ID,PFS_time = PFS, PFS_status = PFS_event)
  
  merge_NSLC <- merge(df_NSLC, cli_NSLC_sel, by = 'Sample')
  
  merge_NSLC$group <- ifelse(merge_NSLC$predictions > median(merge_NSLC$predictions),'High','Low')
  survfit_NSLC <- survfit(Surv(merge_NSLC$PFS_time, merge_NSLC$PFS_status)~group,data = merge_NSLC)
  p3 <- ggsurvplot(survfit_NSLC,data = merge_NSLC,title = 'NSLC',
                   pval = T,risk.table = T)
  parg3 <- arrange_ggsurvplots(list(p3),print = F,ncol = 1,nrow = 1)
  ggsave(filename = paste0('label',as.character(i),'/NSCLC_survplot',as.character(i),'.pdf'),parg3,width = 6,height = 6)
  
}


# 最佳截断值 -------------------------------------------------------------------


if(T){
  ##### GSE181781 #####
  
  df_181781 <- gse181781 %>% filter(CpG %in% features_final)
  rownames(df_181781) <- df_181781$CpG
  df_181781 <- df_181781[,-1]
  df_181781 <- as.data.frame(t(df_181781))
  predictions_181781 <- predict(model,df_181781)
  #保存得分
  df_181781_save <- as.data.frame(df_181781)
  df_181781_save$predictions <- predictions_181781
  write.xlsx(df_181781_save, 
             file = paste0('label',as.character(i),'/gse181781_predictions.xlsx'),
             rowNames = T)
  
  df_181781 <- as.data.frame(df_181781)
  df_181781$predictions <- predictions_181781
  df_181781$Sample <- rownames(df_181781)
  cli_181781 <- read.xlsx('../data/Test/GSE181781_melanoma_immunotherapy_methylationIEC_socres_PD1_phendata.xlsx')
  cli_181781_sel <- cli_181781 %>% 
    select(Sample,PFS_months = `PFS..months.`, PFS_status = Progressed,Score_Predict) %>% 
    mutate(PFS_status = ifelse(PFS_status == 'Yes',1,0))
  
  merge_181781 <- merge(df_181781, cli_181781_sel, by = 'Sample')
  merge_181781$group <- ifelse(merge_181781$predictions > median(merge_181781$predictions),'High','Low')
  
  #最佳截断值
  res_cut <- surv_cutpoint(merge_181781, 
                           time = "PFS_months", 
                           event = "PFS_status", 
                           minprop = 0.2,
                           variables = c("predictions"))
  res_cat <- surv_categorize(res_cut)
  survfit_181781 <- survfit(Surv(PFS_months, PFS_status) ~ predictions, data = res_cat)
  
  group_181781 <- data.frame(
    Sample = merge_181781$Sample,
    Group = res_cat$predictions
    )
  write.csv(group_181781,file = paste0('label',as.character(i),'/181781_SurvCutPoint_group.csv'))
  
  p4 <- ggsurvplot(survfit_181781,data = merge_181781,
                   palette=c("#374E55FF", "#DF8F44FF"),
                   pval = T,risk.table = T,
                   xlab="Follow-up(months)",ylab="Progression-free survival",legend.labs=c("High","Low"))
  parg4 <- arrange_ggsurvplots(list(p4),print = F,ncol = 1,nrow = 1)
  ggsave(filename = paste0('label',as.character(i),'/181781_survplot_best_revised',as.character(i),'.pdf'),parg4,width = 5,height = 6)
  
  ##### GSE175699 #####
  
  df_175699 <- gse175699 %>% filter(V1 %in% features_final)
  rownames(df_175699) <- df_175699$V1
  df_175699 <- df_175699[,-1]
  df_175699 <- as.data.frame(t(df_175699))
  predictions_175699 <- predict(model,df_175699)
  #保存得分
  df_175699_save <- as.data.frame(df_175699)
  df_175699_save$predictions <- predictions_175699
  write.xlsx(df_175699_save, 
             file = paste0('label',as.character(i),'/gse175699_predictions.xlsx'),
             rowNames = T)
  
  
  df_175699 <- as.data.frame(df_175699)
  df_175699$predictions <- predictions_175699
  df_175699$Sample <- rownames(df_175699)
  cli_175699 <- read.csv('../data/Test/GSE175699_methylationIEC.csv')
  cli_175699_sel <- cli_175699 %>% 
    select(Sample = `Patient.ID`,status = `ICI.response..DC.disease.control..PD.progressive.disease..UNK.unknown.`, time = `Overall.treatment.ICI..days.`) %>% 
    mutate(status = ifelse(status == 'PD',1,0))
  
  merge_175699 <- merge(df_175699, cli_175699_sel, by = 'Sample')
  merge_175699$group <- ifelse(merge_175699$predictions > median(merge_175699$predictions),'High','Low')
  
  #最佳截断值
  res_cut <- surv_cutpoint(merge_175699, 
                           time = "time", 
                           event = "status", 
                           minprop = 0.2,
                           variables = c("predictions"))
  res_cat <- surv_categorize(res_cut)
  survfit_175699 <- survfit(Surv(time, status) ~ predictions, data = res_cat)
  
  group_175699 <- data.frame(
    Sample = merge_175699$Sample,
    Group = res_cat$predictions
  )
  write.csv(group_175699,file = paste0('label',as.character(i),'/175699_SurvCutPoint_group.csv'))
  
  
  p5 <- ggsurvplot(survfit_175699,data = merge_175699,
                   palette=c("#374E55FF", "#DF8F44FF"),
                   pval = T,risk.table = T,
                   xlab="Follow-up(days)",ylab="Progression-free survival",legend.labs=c("High","Low"))
  parg5 <- arrange_ggsurvplots(list(p5),print = F,ncol = 1,nrow = 1)
  ggsave(filename = paste0('label',as.character(i),'/175699_survplot_best_revised',as.character(i),'.pdf'),parg5,width = 5,height = 6)
  
  ##### NSLC #####
  
  df_NSLC <- gseNSLC %>% filter(V1 %in% features_final)
  rownames(df_NSLC) <- df_NSLC$V1
  df_NSLC <- df_NSLC[,-1]
  df_NSLC <- as.data.frame(t(df_NSLC))
  predictions_NSLC <- predict(model,df_NSLC)
  
  df_NSLC <- as.data.frame(df_NSLC)
  df_NSLC$predictions <- predictions_NSLC
  df_NSLC$Sample <- rownames(df_NSLC)
  cli_NSLC <- read.xlsx('../data/Test/clinical_NSCLC.xlsx',sheet = 1)
  cli_NSLC <- cli_NSLC[order(cli_NSLC$Patient.ID,decreasing = F),]
  cli_NSLC_sel <- cli_NSLC %>% 
    mutate(Sample = df_NSLC$Sample) %>% 
    select(Sample,Patient.ID,PFS_time = PFS, PFS_status = PFS_event)
  
  merge_NSLC <- merge(df_NSLC, cli_NSLC_sel, by = 'Sample')
  
  merge_NSLC$group <- ifelse(merge_NSLC$predictions > median(merge_NSLC$predictions),'High','Low')
  
  #最佳截断值
  res_cut <- surv_cutpoint(merge_NSLC, 
                           time = "PFS_time", 
                           event = "PFS_status", 
                           minprop = 0.3,
                           variables = c("predictions"))
  res_cat <- surv_categorize(res_cut)
  survfit_NSLC <- survfit(Surv(PFS_time, PFS_status) ~ predictions, data = res_cat)
  
  p6 <- ggsurvplot(survfit_NSLC,data = merge_NSLC,title = 'NSLC',
                   pval = T,risk.table = T)
  parg6 <- arrange_ggsurvplots(list(p6),print = F,ncol = 1,nrow = 1)
  ggsave(filename = paste0('label',as.character(i),'/NSCLC_survplot_best',as.character(i),'.pdf'),parg6,width = 6,height = 6)
  
}

parg <- arrange_ggsurvplots(list(p1,p4,p2,p5,p3,p6),print = F,ncol = 3,nrow = 2)
ggsave(filename = paste0('label',as.character(i),'/all_survplots',as.character(i),'.pdf'),
       parg,width = 18,height = 12)


# 相关性图 --------------------------------------------------------------------

df_TCGA <- merged_data[,features_final]
predictions_TCGA <- predict(model,df_TCGA)
df_TCGA$predictions <- predictions_TCGA
df_TCGA$sample <- rownames(df_TCGA)
df_cor <- merge(df_TCGA, values, by = 'sample')
df_cor <- df_cor %>% 
  select(c('sample', 'predictions', 'SKCM'))
ggscatter(df_cor, x = "predictions", y = "SKCM", 
          color = "#f89239",fill = "lightgray",
          add = "reg.line", conf.int = TRUE, 
          add.params = list( color = "black",fill = "lightgray",fill = "lightgray"),
          cor.coef = T,
          cor.coeff.args = list(),
          #cor.coef.coord = c(25, 40),
          cor.coef.size = 4,
          cor.method = "pearson")+
  xlab('methylationIEC score')+
  ylab('SKCM')+
  theme_bw()
ggsave(filename = paste0('label',as.character(i),'/pearson_cor_TCGA_predictions_SKCM.pdf'),
       width = 4, height = 4)
