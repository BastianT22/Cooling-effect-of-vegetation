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

data <- read.xlsx('E://论文//量化植被降温作用//画图数据//fig4植被降温数据.xlsx',sheetIndex = 1)
#color1 <- c(rgb(108, 154, 139,255,maxColorValue = 255),rgb(232, 153, 141,255,maxColorValue = 255),rgb(238, 210, 204,255,maxColorValue = 255))
color1 <- c(rgb(108, 154, 139,200,maxColorValue = 255),rgb(232, 153, 141,200,maxColorValue = 255),rgb(156, 173, 220,200,maxColorValue = 255))

data <- data[,c('city','Tmean','Tstd','type')]
data[,c('Tmean','Tstd')] <- abs(data[,c('Tmean','Tstd')])
data <- data[-3,]
#data <- melt(data,id.vars=c('city','type'),measure.vars=c('Tmean','Tstd'))

png(file='E:/论文/量化植被降温作用/画图/fig4-R1.png',width=1920,height=1080)
p <- ggplot(data,aes(x=city,y=Tmean,fill=city)) + geom_hline(yintercept = 0,size=1)+
  scale_y_continuous(expand=c(0,0),limits = c(0,2.2)) +
  geom_bar(stat='identity',width=0.6,position=position_dodge(0.6)) +
  scale_fill_manual(values=color1)+
  geom_errorbar(data=data,aes(x=city,ymin=Tmean-Tstd,ymax=Tmean+Tstd),width=0.3,position=position_dodge(0.9),size=1)+
  theme(panel.grid = element_blank(),   # 去掉背景网格
        panel.border = element_rect(fill=NA,color="black",size=0.8,linetype = "solid"),   # 加上边框
        axis.line = element_blank(),   # 去掉坐标轴箭头
        panel.background = element_rect(fill = 'white'),   # 去掉背景填充色
        axis.title.y = element_text(size=50),axis.title.x = element_text(size=45),   # 调整坐标轴标题
        axis.text.y=element_text(size=40),axis.text.x = element_blank(),   # 调整坐标轴标签
        legend.title = element_blank(),legend.text = element_text(size = 50),legend.key.size = unit(70,"pt"),   # 调整图例
        legend.position = 'bottom',
        strip.text = element_text(size=55),strip.background = element_blank(),
        axis.ticks.x.bottom = element_blank(),axis.ticks.y.left = element_blank(),
        plot.margin = unit(c(1,1,1,1), "cm"),   # 调整图像边距 
        plot.title = element_text(hjust=0.5,size=50))+
  ylab(expression("Cooling effect of vegetation (°wrap(~type)
p
dev.off()
