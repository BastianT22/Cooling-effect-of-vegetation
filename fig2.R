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


palette<-brewer.pal(11,"Spectral")
windowsFonts(myFont=windowsFont("微软雅黑"))

city <- c("北京","上海","广佛莞深")

data0 <- NULL

for (l in 1:length(city)){
  data <- read.csv(paste0('E:/植被对城市热岛效应的降温作用//',city[l],'/input/input_5_s2_ac2.csv'))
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
n_data1 <- n_data[,c('FVC_f','FVC_g','FVC_im','ele','wat_cov','urb_cov','temave','city')]

n_data1$city <- gsub('北京','Beijing',n_data1$city)
n_data1$city <- gsub('广佛莞深','MCPRD',n_data1$city)
n_data1$city <- gsub('上海','Shanghai',n_data1$city)
city <- c('Beijing','MCPRD','Shanghai')


fig2_data <- n_data1[,c('FVC_f','FVC_g','ele','temave','city')]
fig2_data <- reshape2::melt(fig2_data,id.vars=c('temave','city'),variable.name = "x_type",value.name="x_value")
fig2_data$x_type <- gsub('FVC_f','△For',fig2_data$x_type)
fig2_data$x_type <- gsub('FVC_g','△Gra',fig2_data$x_type)
fig2_data$x_type <- gsub('ele','△Ele',fig2_data$x_type)


png(file='E:/论文/量化植被降温作用/画图/fig2-1-R1.png',width=1500,height=1500)
p2 <- ggplot(data = fig2_data,aes(x=temave,y=x_value)) + ylab("") + xlab("△Tave (°C)")+
  #geom_pointdensity(size=2)+scale_color_gradientn('Counts',colours = rev(palette))+
  geom_point(size=3,color = "#0072B2", alpha=0.3) +
  geom_smooth(method='lm',se=F,color='black')+
  stat_cor(data=fig2_data,method='spearman',size=7,label.x.npc="left",label.y.npc="bottom")+
  theme(panel.background = element_rect(fill = 'white'),panel.grid.major = element_blank(),
        panel.border = element_rect(fill=NA,color="black",size=0.8,linetype = "solid"),axis.ticks = element_blank(),
        axis.text.x=element_text(size=25),axis.text.y=element_text(size=25),
        axis.title.x = element_text(size=25),axis.title.y = element_text(size=25),
        legend.title=element_text(size=40,margin = margin(b = 10)),legend.text=element_text(size=35),legend.key.size = unit(60,'pt'),
        plot.title = element_text(hjust = 0.5,size=35),legend.position = 'none',
        strip.text = element_text(size=30),strip.text.y = element_text(angle=0,size=25),
        strip.background = element_blank())+
  facet_grid(x_type~city,scales = 'free')
p2
dev.off()


library(ggplot2)
library(ggpubr)  # 如果需要使用 stat_cor
library(viridis) # 如果要使用viridis调色板

png(file='E:/论文/量化植被降温作用/画图/fig2-1-R1.png', width=1500, height=1500)

p2 <- ggplot(data = fig2_data, aes(x = temave, y = x_value)) +
  labs(x = expression(Delta~"T (°C)"), y = "") +
  geom_point(size = 2, color = "#0072B2", alpha=0.6) +  # 稍微减小点的透明度
  geom_smooth(method = 'lm', se = FALSE, color = 'black', size = 0.8) +
  stat_cor(data = fig2_data, method = 'spearman', size = 5, label.x.npc = "left", label.y.npc = "bottom") +
  
  theme_minimal(base_size = 15) +  # 使用简约主题
  theme(panel.grid.major = element_line(size = 0.5, linetype = 'dashed', color = "grey80"),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, size = 1),
        axis.ticks = element_line(color = "black"),
        axis.text.x = element_text(size = 20, family = "Arial"),
        axis.text.y = element_text(size = 20, family = "Arial"),
        axis.title.x = element_text(size = 20, family = "Arial", face = "bold"),
        axis.title.y = element_text(size = 20, family = "Arial", face = "bold"),
        legend.title = element_text(size = 15, margin = margin(b = 5)),
        legend.text = element_text(size = 12),
        legend.key.size = unit(1.5, 'cm'),
        plot.title = element_text(hjust = 0.5, size = 25, family = "Arial", face = "bold"),
        legend.position = 'none',
        strip.text = element_text(size = 15, family = "Arial"),
        strip.background = element_blank()) +
  
  facet_grid(x_type ~ city, scales = 'free') +
  ggtitle("Analysis of Vegetation Cooling Effects") +  # 调整标题
  theme(plot.title = element_text(size = 25, family = "Arial", face = "bold"))

p2
dev.off()