### Lasso Cox ###
BiocManager::install("glmnet")
library("glmnet") ## 鍔犺浇R鍖?
library(tidyverse)
survival[7,2]<-2
lncrnapairzong$OS.time<-survival$OS.time
lncrnapairzong11<-lncrnapairzong[,GetFactor3]%>% as.matrix()
lncrnapairzong11<-na.omit(lncrnapairzong11)
expr_PAAD <- dfPAAD4[,-c(1:2)] %>% as.matrix() ## 鏍规嵁R鍖呯殑瑕佹眰锛屽皢鏁版嵁闇€瑕佺瓫閫夌殑閮ㄥ垎鎻愬彇杞崲涓虹煩闃?

cvfit = cv.glmnet(lncrnapairzong11,
                  Surv(lncrnapairzong$OStime,lncrnapairzong$OS), 
                  nfold=100,
                  family = 'cox'
) 
library(tidyverse)
pdf('D:/Program Files/Plot1_Lasso_11.pdf')

plot(cvfit)## 鐢诲浘
dev.off()

fit <- glmnet(lncrnapairzong11,
              Surv(lncrnapairzong$OStime,lncrnapairzong$OS), 
              family = 'cox') 

pdf('D:/Program Files/Plot3_Lasso_2.pdf')
plot(fit, label = TRUE)
dev.off()


coef.min = coef(cvfit, s = "lambda.min")  ## lambda.min & lambda.1se

active.min = which(coef.min != 0 ) ## 鎵惧嚭閭ｄ簺鍥炲綊绯绘暟娌℃湁琚儵缃氫负0鐨?

(lasso_geneids <- colnames(lncrnapairzong11)[active.min]) ## 鎻愬彇鍩哄洜鍚嶇О

## 灏嗕笂杩癏ub鐗瑰緛鍩哄洜绾冲叆澶氬洜绱燾ox鍒嗘瀽

BaSurv <- Surv(time = lncrnapairzong1$OStime, ## 鐢熷瓨鏃堕棿
               event = lncrnapairzong1$OS)
fml <-  as.formula(paste0('BaSurv~',paste0(c(lasso_geneids),collapse = '+'))) 

MultiCox = coxph(fml, data = lncrnapairzong1) ## 澶氬洜绱燙ox鍥炲綊,娉ㄦ剰瑕佹槸鏁板€煎瀷
MultiSum <- summary(MultiCox) ## 鎻愬彇鍒嗘瀽缁撴灉

riskscore<- predict(MultiCox,type= "risk",newdata=PRGju1)

lncrnapairzong1$signature <- riskscore


## KM分析 ##
library(ggplot2)
library(survminer)
PRGju1$OStime<-lncrnapairzong1$OStime
PRGju1$OS<-lncrnapairzong1$OS
library(survival)
lncrnapairzong1$signature_by2 <- ifelse(lncrnapairzong1$signature > median(lncrnapairzong1$signature),'High-Score','Low-Score') ## 杩欓噷鐨勫懡鍚嶈娉ㄦ剰锛侊紒锛?

fit <- survfit(Surv(OStime, OS)~signature_by2,data = lncrnapairzong1)

p <- ggsurvplot(fit, conf.int=T, pval=T, risk.table=T, legend.labs = c('High-Score','Low-Score'),
                legend.title='Risk Score', palette = c("orchid2","dodgerblue2"),
                risk.table.height = 0.3)

pdf('D:/Program Files/PRL_Signature_KMplot.pdf',onefile = F,width = 8,height = 6)
print(p)
dev.off()