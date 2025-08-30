library(ggpointdensity)
library(ggplot2)
library(RColorBrewer)
library(ggpmisc)
library(Hmisc)
library(MASS)
library(car)
library(dplyr)
library(pacman)
library(xlsx)
library(reshape2)
library(ggspatial)
library(glmnet)
library(ppcor)
library(ggpubr)
library(caret)

palette<-brewer.pal(11,"Spectral")
windowsFonts(myFont=windowsFont("微软雅黑"))

city <- c("北京","上海","广佛莞深")

data0 <- NULL

for (l in 1:length(city)){
  data <- read.csv(paste0('E://植被对城市热岛效应的降温作用//',city[l],'/input//input_5_s2_ac2.csv'))
  data <- data[,c('ID','year','mon','day','lat','FVC_f','FVC_g','FVC_im','FVC_ot','urb_cov','wat_cov','ele','temave')]
  data$FVC_im <- data$FVC_im / data$urb_cov
  id <- unique(data$ID)
  data$date <- paste(data$year,data$mon,data$day,sep='-')
  date <- unique(data$date)
  n_data <- NULL
  for (i in 1:(length(id) - 1)){
    for (j in (i + 1):length(id)){
      for (k in 1:length(date)){
        if (nrow(data[data$ID==id[i] & data$date == date[k],-ncol(data)]) == 0){
          next
        }
        if (nrow(data[data$ID==id[j] & data$date == date[k],-ncol(data)]) == 0){
          next
        }
        n_data <- rbind(n_data,data[data$ID==id[i] & data$date == date[k],-ncol(data)] - data[data$ID==id[j] & data$date == date[k],-ncol(data)])
      }
      
    }
    print(i)
  }
  print(city[l])
  n_data <- cbind(n_data, rep(city[l],nrow(n_data)))
  colnames(n_data) <- c('ID','year','mon','day','lat','FVC_f','FVC_g','FVC_im','FVC_ot','urb_cov','wat_cov','ele','temave','city')
  data0 <- rbind(data0, n_data)
}


n_data <- data0[data0$ID != 0,]
n_data <- na.omit(n_data)
# normalization
n_data1 <- n_data[,c('FVC_f','FVC_g','FVC_im','ele','wat_cov','urb_cov','temave','city')]

n_data1$city <- gsub('北京','Beijing',n_data1$city)
n_data1$city <- gsub('广佛莞深','MCPRD',n_data1$city)
n_data1$city <- gsub('上海','Shanghai',n_data1$city)
city <- c('Beijing','MCPRD','Shanghai')

r2_list <- NULL
coef_list <- NULL
rmse_list <- NULL
n_list <- NULL
p_list <- NULL
vif_list <- NULL
n_data1$pred <- rep(0,nrow(n_data1))

set.seed(22)

cross_data <- NULL

for (i in 1:length(city)){
  tmp1 <- n_data1[n_data1$city==city[i],-ncol(n_data1)]
  folds <- createFolds(y=tmp1$temave,k=10)
  pred <- NULL
  test <- NULL
  for (j in 1:10){
    f_test <- tmp1[folds[[j]],]
    f_train <- tmp1[-folds[[j]],]
    if (i != 3){
      mlr_tmp <- lm(temave~FVC_f +FVC_g+ele,data=f_train)
    }
    else{
      mlr_tmp <- lm(temave~FVC_g + ele,data=f_train)
    }
    f_pred <- as.data.frame(lapply(predict(mlr_tmp,f_test),as.numeric))
    pred <- rbind(pred,t(f_pred))
    test <- rbind(test,t(as.data.frame(lapply(f_test$temave,as.numeric))))
    #print(sqrt(mean((test-pred)^2)))
  }
  sst <- sum((test - mean(test[,1]))^2)
  sse <- sum((pred - test)^2)
  # R-Squared
  rsq <- 1 - sse/sst
  tmp_data <- cbind(test,pred)
  tmp_data <- cbind(tmp_data,rep(city[i],nrow(tmp1)))
  colnames(tmp_data) <- c('obs','sim','city')
  tmp_data <- as.data.frame(tmp_data)
  cross_data <- rbind(cross_data,tmp_data)
  
  r2_list <- append(r2_list,rsq)
  rmse_list <- append(rmse_list,sqrt(mean((pred-test)^2)))
  n_list <- append(n_list,nrow(tmp1))
}
cross_data[,c('sim','obs')] <- as.data.frame(lapply(cross_data[,c('sim','obs')], as.numeric))

label_data <- NULL
r2_label <- paste0('Rsq=',round(r2_list,3))
rmse_label <- paste0('RMSE=',round(rmse_list,3),'°C')
n_label <- paste0('n=',n_list)
label_data <- as.data.frame(cbind(r2_label,rmse_label))
label_data <- cbind(label_data,city)
label_data <- cbind(label_data,n_label)

png(file='E:/论文/量化植被降温作用/画图3-cv.png-new',width=1920,height=1080)
p2 <- ggplot(data = cross_data,aes(x=sim,y=obs)) + 
  geom_pointdensity(size=2) + scale_color_gradientn('Point counts',colours = rev(palette))+
  geom_abline(intercept = 0,slope=1) + ylim(-7,7) + xlim(-7,7)+
  xlab('SIM ??T △T (°C)')+ylab('OBS △T (°+
  theme(panel.background = element_rect(fill = 'white'),panel.grid.major = element_blank(),
        panel.border = element_rect(fill=NA,color="black",size=0.8,linetype = "solid"),axis.ticks = element_blank(),
        axis.text.x=element_text(size=30),axis.text.y=element_text(size=30),
        axis.title.x = element_text(size=30),axis.title.y = element_text(size=30),
        legend.title=element_text(size=40,margin = margin(b = 200)),legend.text=element_text(size=35),
        legend.key.height = unit(40,'pt'),legend.key.width = unit(310,'pt'),
        legend.position = 'bottom',#
        plot.title = element_text(hjust = 0.5,size=35),
        strip.text = element_text(size=35),
        strip.background = element_blank())+
  geom_text(data=label_data,x = 5,y = -3.5,aes(label = n_label),size = 9)+
  geom_text(data=label_data,x = 5,y = -4.5,aes(label = r2_label),size = 9)+
  geom_text(data=label_data,x = 5,y = -5.5,aes(label = rmse_label),size = 9)+
  facet_wrap(~city)
p2
dev.off()