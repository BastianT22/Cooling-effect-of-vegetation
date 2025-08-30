library(ggplot2)
library(ggpointdensity)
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

data <- read.xlsx('E://论文//量化植被降温作用//画图数据//fig5植被降温时间序列.xlsx',sheetIndex = 1)
color1 <- c(rgb(108, 154, 139,255,maxColorValue = 255),rgb(232, 153, 141,255,maxColorValue = 255),rgb(156, 173, 220,255,maxColorValue = 255))
color2 <- c(rgb(108, 154, 139,120,maxColorValue = 255),rgb(232, 153, 141,120,maxColorValue = 255),rgb(156, 173, 220,120,maxColorValue = 255))
data_T <- data[,c('city','year','Tmean','Tstd','type')]
data <- data[,c('city','year','mean','ratio','Tmean','type')]
data <- data[data$Tmean != 0,]
data_T <- data_T[data_T$Tmean != 0,]
data <- melt(data,id.vars = c("city",'year','type'),measure.vars = c("mean","ratio","Tmean"))


png(file='E:/论文/量化植被降温作用/画图/fig5_T_R1.png',width=1920,height=1080)
p1 <- ggplot(data=data_T,aes(x=year,y=Tmean,colour=city)) + 
  geom_point(size=9)+
  geom_line(size=2)+
  scale_color_manual(values=color1)+
  #geom_ribbon(data=data,aes(x=year,ymin=Tmean-Tstd,ymax=Tmean+Tstd,fill=city),color=NA)+
  #scale_fill_manual(values=color2)+
  scale_x_continuous(expand=c(0,0.1))+
  scale_y_continuous(expand=c(0,0.1))+
  theme(panel.grid = element_blank(),   # 去掉背景网格
        panel.border = element_rect(fill=NA,color="black",size=0.8,linetype = "solid"),   # 加上边框
        axis.line = element_blank(),   # 去掉坐标轴箭头
        panel.background = element_rect(fill = 'white'),   # 去掉背景填充色
        axis.title.y = element_text(size=50),axis.title.x = element_text(size=45),   # 调整坐标轴标题
        axis.text.y=element_text(size=40),axis.text.x = element_text(size=40),   # 调整坐标轴标签
        legend.title = element_blank(),legend.text = element_text(size = 50),legend.key.size = unit(70,"pt"),   # 调整图例
        legend.position = 'bottom',
        strip.text = element_text(size=55),strip.background = element_blank(),
        axis.ticks.x.bottom = element_blank(),axis.ticks.y.left = element_blank(),
        plot.margin = unit(c(1,2,1,1), "cm"),   # 调整图像边距 
        plot.title = element_text(hjust=0.5,size=50))+
  ylab(expression("Cooling effect of vegetation (°C)"))+xlab("")+
  facet_wrap(~type,scales='free')
p1
dev.off()

png(file='E:/论文/量化植被降温作用/画图/fig5_FVC_R1.png',width=1920,height=1080)
p2 <- ggplot(data=data[data$variable=='mean',],aes(x=year,y=value,colour=city)) + 
  geom_point(size=9)+
  geom_line(size=2)+
  scale_color_manual(values=color1)+
  scale_x_continuous(expand=c(0,0.1))+
  scale_y_continuous(expand=c(0,0.1))+
  theme(panel.grid = element_blank(),   # 去掉背景网格
        panel.border = element_rect(fill=NA,color="black",size=0.8,linetype = "solid"),   # 加上边框
        axis.line = element_blank(),   # 去掉坐标轴箭头
        panel.background = element_rect(fill = 'white'),   # 去掉背景填充色
        axis.title.y = element_text(size=50),axis.title.x = element_text(size=45),   # 调整坐标轴标题
        axis.text.y=element_text(size=40),axis.text.x = element_text(size=40),   # 调整坐标轴标签
        legend.title = element_blank(),legend.text = element_text(size = 50),legend.key.size = unit(70,"pt"),   # 调整图例
        legend.position = 'bottom',
        strip.text = element_text(size=55),strip.background = element_blank(),
        axis.ticks.x.bottom = element_blank(),axis.ticks.y.left = element_blank(),
        plot.margin = unit(c(1,2,1,1), "cm"),   # 调整图像边距 
        plot.title = element_text(hjust=0.5,size=50))+
  ylab(expression("FVC"))+xlab("")+
  facet_wrap(~type,scales='free')
p2
dev.off()

png(file='E:/论文/量化植被降温作用/画图/fig5_ratio_R1.png',width=1920,height=1080)
p3 <- ggplot(data=data[data$variable=='ratio',],aes(x=year,y=value,colour=city)) + 
  geom_point(size=9)+
  geom_line(size=2)+
  scale_color_manual(values=color1)+
  scale_x_continuous(expand=c(0,0.1))+
  scale_y_continuous(expand=c(0,0.1))+
  theme(panel.grid = element_blank(),   # 去掉背景网格
        panel.border = element_rect(fill=NA,color="black",size=0.8,linetype = "solid"),   # 加上边框
        axis.line = element_blank(),   # 去掉坐标轴箭头
        panel.background = element_rect(fill = 'white'),   # 去掉背景填充色
        axis.title.y = element_text(size=50),axis.title.x = element_text(size=45),   # 调整坐标轴标题
        axis.text.y=element_text(size=40),axis.text.x = element_text(size=40),   # 调整坐标轴标签
        legend.title = element_blank(),legend.text = element_text(size = 50),legend.key.size = unit(70,"pt"),   # 调整图例
        legend.position = 'bottom',
        strip.text = element_text(size=55),strip.background = element_blank(),
        axis.ticks.x.bottom = element_blank(),axis.ticks.y.left = element_blank(),
        plot.margin = unit(c(1,2,1,1), "cm"),   # 调整图像边距expression("Area ratio of vegetation"))+xlab("")+
  facet_wrap(~type,scales='free')
p3
dev.off()
