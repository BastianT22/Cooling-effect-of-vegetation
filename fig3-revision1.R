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
library(plyr)


palette<-brewer.pal(11,"Spectral")
windowsFonts(myFont=windowsFont("微软雅黑"))

city <- c("北京","上海","广佛莞深")
city_pinyin <- c('bj','sh','gz')
dist_list <- c('100','200','500','1000','2000','5000')

data0 <- NULL

for (l in 1:2){
  for (d in 1:length(dist_list)){
    data <- read.csv(paste0('E://植被对城市热岛效应的降温作用//',city[l],'/veg/new//',city_pinyin[l],'_',dist_list[d],'_veg_stats_all.csv'))
    data$radius <- dist_list[d]
    data$city <- city[l]
    
    data0 <- rbind.fill(data0, data)  # 会自动补 NA
    
  }
}

for (l in 3:3){
  for (d in 1:length(dist_list)){
    data1 <- read.csv(paste0('E://植被对城市热岛效应的降温作用//',city[l],'/veg/new//',city_pinyin[l],'_',dist_list[d],'_veg_stats_all_part1.csv'))
    data2 <- read.csv(paste0('E://植被对城市热岛效应的降温作用//',city[l],'/veg/new//',city_pinyin[l],'_',dist_list[d],'_veg_stats_all_part2.csv'))
    data <- rbind(data1,data2)
    data$radius <- dist_list[d]
    data$city <- city[l]
    
    data0 <- rbind.fill(data0, data)  # 会自动补 NA
    
  }
}  

data0$date <- as.Date(data0$date)
colnames(data0)[colnames(data0) == 'stationid'] <- 'ID'


site_list <- unique(data0$ID)
Ta_data <- NULL
for (l in 1:length(site_list)){
  tmp <- read.csv(paste0('E:/CMA_data/out/all_append/',as.character(site_list[l]),'.csv'))
  Ta_data <- rbind(Ta_data,tmp)
  print(l)
}

Ta_data$date <- as.Date(with(Ta_data, paste(year, mon, day, sep = "-")), format = "%Y-%m-%d")
Ta_data <- Ta_data[,c('date','ID','lat','ele','temave','temmax','temmin','wsave')]
Ta_data <- Ta_data[Ta_data$date >= '2016-01-01',]

merge_data <- merge(data0,Ta_data,by=c('date','ID'))

#' 计算站点到最近大型水体的距离（改进版）
#'
#' @param sites_path 站点矢量文件路径（字符串）或sf对象
#' @param landuse_path 土地利用栅格文件路径（字符串）或SpatRaster对象
#' @param water_code 水体在栅格中的代码值，默认为5
#' @param min_area_km2 大型水体的最小面积阈值（平方千米），默认为1
#' @param simplify_tolerance 多边形简化容差（米），用于优化性能，默认为NULL（不简化）
#' @param output_path 输出文件路径，默认为NULL（不保存文件）
#' 
#' @return 包含距离信息的sf对象

calc_distance_to_water_robust <- function(
    sites_path, 
    landuse_path, 
    water_code = 5, 
    min_area_km2 = 1.0,
    agg_factor = 1,
    connectivity = 4,
    buffer_dist = 10000,
    output_path = NULL
) {
  
  library(sf)
  library(terra)
  library(dplyr)
  
  cat("开始处理...\n")
  
  # 1. 读取数据
  cat("读取数据...\n")
  sites <- if (inherits(sites_path, "sf")) sites_path else st_read(sites_path, quiet = TRUE)
  landuse <- if (inherits(landuse_path, "SpatRaster")) landuse_path else rast(landuse_path)
  
  cat("站点数量:", nrow(sites), "\n")
  
  # 2. 统一坐标系
  target_crs <- "EPSG:32650"
  
  if(st_is_longlat(st_crs(landuse))) {
    cat("转换栅格为UTM投影...\n")
    landuse <- project(landuse, target_crs)
    cat("转换后分辨率: ", res(landuse)[1], "×", res(landuse)[2], "米\n")
  }
  
  if(st_is_longlat(st_crs(sites))) {
    sites <- st_transform(sites, target_crs)
  }
  
  # 3. 提取水体
  cat("提取水体栅格...\n")
  water_raster <- landuse == water_code
  water_raster[water_raster == 0] <- NA
  
  water_pixels <- sum(!is.na(values(water_raster)))
  cat("水体像元数量: ", water_pixels, "\n")
  
  # 4. 缓冲区裁剪
  if(!is.null(buffer_dist)) {
    cat("创建缓冲区并裁剪...\n")
    buffer_area <- st_buffer(st_union(sites), dist = buffer_dist)
    water_raster <- terra::mask(water_raster, vect(buffer_area))
    water_raster <- terra::crop(water_raster, vect(buffer_area))
    cat("裁剪后水体像元数量: ", sum(!is.na(values(water_raster))), "\n")
  }
  
  # 5. 降采样
  if(agg_factor > 1) {
    cat("降采样，因子:", agg_factor, "\n")
    water_raster <- aggregate(water_raster, fact = agg_factor, fun = max, na.rm = TRUE)
    cat("降采样后分辨率: ", res(water_raster)[1], "×", res(water_raster)[2], "米\n")
  }
  
  current_res <- res(water_raster)
  pixel_area_m2 <- current_res[1] * current_res[2]
  
  # 6. 连通性分析
  cat("连通性分析...\n")
  water_patches <- patches(water_raster, directions = connectivity, zeroAsNA = TRUE)
  
  patch_values <- values(water_patches, na.rm = TRUE)
  unique_patches <- unique(patch_values)
  unique_patches <- unique_patches[!is.na(unique_patches)]
  
  cat("识别出", length(unique_patches), "个独立水体斑块\n")
  cat("前10个斑块ID:", head(unique_patches, 10), "\n")
  
  # 7. 计算斑块面积并筛选
  cat("统计斑块面积...\n")
  
  patch_stats <- data.frame(
    patch_id = as.integer(unique_patches),
    pixel_count = 0L,
    area_km2 = 0.0,
    stringsAsFactors = FALSE
  )
  
  for(i in seq_along(unique_patches)) {
    patch_id <- unique_patches[i]
    pixel_count <- sum(values(water_patches) == patch_id, na.rm = TRUE)
    area_km2 <- pixel_count * pixel_area_m2 / 1e6
    patch_stats$pixel_count[i] <- pixel_count
    patch_stats$area_km2[i] <- area_km2
  }
  
  patch_stats <- patch_stats[order(-patch_stats$area_km2), ]
  
  cat("面积范围:", round(min(patch_stats$area_km2), 6), "-", 
      round(max(patch_stats$area_km2), 2), "km²\n")
  
  cat("patch_stats前5行:\n")
  print(head(patch_stats, 5))
  
  # 8. 筛选大型水体
  large_patches <- patch_stats[patch_stats$area_km2 >= min_area_km2, ]
  
  cat("符合条件(>= ", min_area_km2, "km²)的大型水体:", nrow(large_patches), "个\n")
  
  if(nrow(large_patches) == 0) {
    cat("警告：无符合面积条件的水体！\n")
    cat("最大水体面积:", round(max(patch_stats$area_km2), 4), "km²\n")
    stop("无符合条件的大型水体")
  }
  
  cat("符合条件的大型水体列表:\n")
  for(i in 1:min(5, nrow(large_patches))) {
    cat("  ", i, ":", round(large_patches$area_km2[i], 4), "km² (斑块ID:", 
        large_patches$patch_id[i], ")\n")
  }
  
  cat("large_patches结构:\n")
  print(str(large_patches))
  cat("large_patches$patch_id:", large_patches$patch_id, "\n")
  
  # 9. 创建大型水体掩模
  cat("创建大型水体掩模（面积>= ", min_area_km2, "km²）...\n")
  
  patch_vals <- values(water_patches)
  
  cat("patch_vals类型:", class(patch_vals), ", 范围:", range(patch_vals, na.rm = TRUE), "\n")
  cat("large_patches$patch_id类型:", class(large_patches$patch_id), "\n")
  cat("large_patches$patch_id值:", large_patches$patch_id, "\n")
  
  large_patch_ids <- as.integer(large_patches$patch_id)
  patch_vals_int <- as.integer(patch_vals)
  
  is_large_water <- patch_vals_int %in% large_patch_ids
  is_large_water[is.na(patch_vals_int)] <- FALSE
  
  cat("匹配的像元数量:", sum(is_large_water), "\n")
  
  large_water_mask <- water_patches
  large_water_mask[] <- NA
  
  if(sum(is_large_water) > 0) {
    values(large_water_mask)[is_large_water] <- 1
  } else {
    cat("尝试备用方法创建掩模...\n")
    for(patch_id in large_patch_ids) {
      patch_mask <- water_patches == patch_id
      large_water_mask[patch_mask & !is.na(patch_mask)] <- 1
    }
  }
  
  mask_pixels <- sum(!is.na(values(large_water_mask)))
  expected_pixels <- sum(large_patches$pixel_count)
  
  cat("大型水体掩模像元数:", mask_pixels, "\n")
  cat("预期像元数:", expected_pixels, "\n")
  
  if(mask_pixels == 0) {
    cat("所有方法失败，使用前5个最大水体作为备用...\n")
    top_patches <- head(patch_stats, min(5, nrow(patch_stats)))
    large_water_mask <- water_patches
    large_water_mask[] <- NA
    
    for(patch_id in top_patches$patch_id) {
      patch_mask <- water_patches == as.integer(patch_id)
      large_water_mask[patch_mask & !is.na(patch_mask)] <- 1
    }
    
    mask_pixels <- sum(!is.na(values(large_water_mask)))
    cat("备用方法创建的掩模像元数:", mask_pixels, "\n")
    
    if(mask_pixels == 0) {
      stop("无法创建有效的水体掩模")
    }
  }
  
  # 10. 计算距离 - 修正坐标系比较
  cat("计算到大型水体的距离...\n")
  
  # 计算距离栅格
  dist_raster <- distance(large_water_mask)
  
  # 修正的坐标系比较和转换
  tryCatch({
    # 使用terra的crs函数获取坐标系字符串
    crs_sites <- terra::crs(vect(sites))
    crs_raster <- terra::crs(dist_raster)
    
    cat("Sites CRS:", substr(crs_sites, 1, 50), "...\n")
    cat("Raster CRS:", substr(crs_raster, 1, 50), "...\n")
    
    # 安全的坐标系比较
    if(is.na(crs_sites) || is.na(crs_raster) || crs_sites != crs_raster) {
      cat("坐标系不匹配，进行投影转换...\n")
      sites_vect <- terra::project(vect(sites), crs(dist_raster))
    } else {
      cat("坐标系匹配，无需转换\n")
      sites_vect <- vect(sites)
    }
  }, error = function(e) {
    cat("坐标系比较出错，直接使用原始站点:", e$message, "\n")
    sites_vect <- vect(sites)
  })
  
  # 提取距离值
  tryCatch({
    distance_data <- extract(dist_raster, sites_vect, method = "simple")
    distances <- distance_data[, ncol(distance_data)]
    
    # 处理NA值
    na_count <- sum(is.na(distances))
    if(na_count > 0) {
      cat("发现", na_count, "个NA值，尝试双线性插值...\n")
      distance_data_bilinear <- extract(dist_raster, sites_vect, method = "bilinear")
      distances_bilinear <- distance_data_bilinear[, ncol(distance_data_bilinear)]
      distances[is.na(distances)] <- distances_bilinear[is.na(distances)]
      distances[is.na(distances)] <- 0
    }
    
    # 赋值结果
    sites$distance_to_large_water_m <- distances
    sites$distance_to_large_water_km <- distances / 1000
    
    cat("距离计算成功\n")
    cat("距离范围:", round(range(distances), 1), "米\n")
    
  }, error = function(e) {
    cat("距离提取失败:", e$message, "\n")
    # 使用默认值
    sites$distance_to_large_water_m <- rep(NA, nrow(sites))
    sites$distance_to_large_water_km <- rep(NA, nrow(sites))
    warning("距离计算失败，使用NA值")
  })
  
  # 11. 添加最近水体信息
  cat("添加最近水体信息...\n")
  tryCatch({
    water_poly <- as.polygons(large_water_mask)
    water_sf <- st_as_sf(water_poly)
    
    if(nrow(water_sf) > 0) {
      # 确保坐标系一致
      target_crs_sites <- st_crs(sites)
      if(st_crs(water_sf) != target_crs_sites) {
        water_sf <- st_transform(water_sf, target_crs_sites)
      }
      
      water_sf$area_km2 <- as.numeric(st_area(water_sf)) / 1e6
      
      distances_matrix <- st_distance(sites, water_sf)
      min_indices <- apply(distances_matrix, 1, which.min)
      
      sites$nearest_large_water_area_km2 <- water_sf$area_km2[min_indices]
      sites$nearest_large_water_id <- min_indices
      
      cat("成功添加最近水体信息\n")
    }
  }, error = function(e) {
    cat("添加最近水体信息失败:", e$message, "\n")
    sites$nearest_large_water_area_km2 <- rep(NA, nrow(sites))
    sites$nearest_large_water_id <- rep(NA, nrow(sites))
  })
  
  # 12. 输出统计
  cat("\n=== 最终结果 ===\n")
  cat("站点数量:", nrow(sites), "\n")
  cat("使用的大型水体数量:", nrow(large_patches), "\n")
  cat("面积阈值:", min_area_km2, "km²\n")
  
  if(!all(is.na(sites$distance_to_large_water_m))) {
    cat("到大型水体距离统计:\n")
    cat("  最小:", round(min(sites$distance_to_large_water_m, na.rm = TRUE), 1), "米\n")
    cat("  最大:", round(max(sites$distance_to_large_water_m, na.rm = TRUE), 1), "米\n")
    cat("  平均:", round(mean(sites$distance_to_large_water_m, na.rm = TRUE), 1), "米\n")
    cat("  中位数:", round(median(sites$distance_to_large_water_m, na.rm = TRUE), 1), "米\n")
    cat("前5个站点的距离(米):", round(head(sites$distance_to_large_water_m, 5), 1), "\n")
  } else {
    cat("警告：所有距离值均为NA\n")
  }
  
  # 13. 保存
  if(!is.null(output_path)) {
    cat("保存到:", output_path, "\n")
    tryCatch({
      st_write(sites, output_path, append = FALSE, quiet = TRUE, delete_dsn = TRUE)
      cat("保存成功!\n")
    }, error = function(e) {
      cat("保存失败:", e$message, "\n")
    })
  }
  
  return(list(
    sites = sites,
    large_patches = large_patches,
    all_patches = patch_stats,
    distance_raster = if(exists("dist_raster")) dist_raster else NULL,
    large_water_mask = large_water_mask
  ))
}

# 运行函数，获取每个站点10km缓冲区内距离面积＞1km^2的水体的距离
dist_bj <- calc_distance_to_water_robust(
  sites_path = "E:/projects/cooling_effects_of_veg/data/bj_site.shp", 
  landuse_path = "E:/论文/量化植被降温作用/画图数据/Fig.1研究区/bj_clcd.tif",
  water_code = 5,
  min_area_km2 = 1.0,
  agg_factor = 3,
  connectivity = 4,
  buffer_dist = 10000,
  output_path = "E:/projects/cooling_effects_of_veg/bj_sites_with_large_water_dist.gpkg"
)

dist_sh <- calc_distance_to_water_robust(
  sites_path = "E:/projects/cooling_effects_of_veg/data/sh_site.shp", 
  landuse_path = "E:/论文/量化植被降温作用/画图数据/Fig.1研究区/sh_clcd.tif",
  water_code = 5,
  min_area_km2 = 1.0,
  agg_factor = 3,
  connectivity = 4,
  buffer_dist = 10000,
  output_path = "E:/projects/cooling_effects_of_veg/sh_sites_with_large_water_dist.gpkg"
)

dist_gz <- calc_distance_to_water_robust(
  sites_path = "E:/projects/cooling_effects_of_veg/data/gz_site.shp", 
  landuse_path = "E:/论文/量化植被降温作用/画图数据/Fig.1研究区/gz_clcd.tif",
  water_code = 5,
  min_area_km2 = 1.0,
  agg_factor = 3,
  connectivity = 4,
  buffer_dist = 10000,
  output_path = "E:/projects/cooling_effects_of_veg/gz_sites_with_large_water_dist.gpkg"
)

dist_bj$sites <- dist_bj$sites[, -13]
dist_sh$sites <- dist_sh$sites[, -13]
dist_gz$sites <- dist_gz$sites[, -13]

names(dist_bj$sites)
names(dist_sh$sites)
names(dist_gz$sites)

dist <- rbind(dist_bj$sites,dist_sh$sites,dist_gz$sites)
colnames(dist)[colnames(dist) == "distance_to_large_water_m"] <- "dist"
colnames(dist)[colnames(dist) == "stationid"] <- "ID"

merge_data <- merge(merge_data,dist[,c('ID','dist')],by='ID')
merge_data[merge_data$ID == 58460,'dist'] <- 1280
merge_data[merge_data$ID == 58463,'dist'] <- 7500
merge_data[merge_data$ID == 58369,'dist'] <- 10000
merge_data[merge_data$ID == 59493,'dist'] <- 400

merge_data[merge_data$ID == 59493,'CNT_water'] <- merge_data[merge_data$ID == 59493,'CNT_water'] + merge_data[merge_data$ID == 59480,'CNT_total'] - merge_data[merge_data$ID == 59493,'CNT_total']
merge_data[merge_data$ID == 59493,'CNT_total'] <- merge_data[merge_data$ID == 59493,'CNT_total'] + merge_data[merge_data$ID == 59480,'CNT_total'] - merge_data[merge_data$ID == 59493,'CNT_total']
merge_data$F_forest <- merge_data$CNT_forest / merge_data$CNT_total
merge_data$F_grass <- merge_data$CNT_grass / merge_data$CNT_total
merge_data$F_impervious <- merge_data$CNT_impervious / merge_data$CNT_total
merge_data$F_shrub <- merge_data$CNT_shrub / merge_data$CNT_total
merge_data$F_water <- merge_data$CNT_water / merge_data$CNT_total

merge_data$F_ava <- merge_data$F_forest + merge_data$F_grass + merge_data$F_impervious + merge_data$F_shrub + merge_data$F_water

merge_data[merge_data$wsave >= 900000,'wsave'] <- NA
merge_data[,c('CNT_forest','CNT_grass','CNT_impervious','CNT_shrub','CNT_water','CNT_total')] <- NULL

merge_data$f_abund <- merge_data$FVC_forest_mean * merge_data$F_forest
merge_data$g_abund <- merge_data$FVC_grass_mean * merge_data$F_grass
merge_data$im_abund <- merge_data$FVC_impervious_mean * merge_data$F_impervious
merge_data$sh_abund <- merge_data$FVC_shrub_mean * merge_data$F_shrub

merge_data <- merge_data[merge_data$city == '广佛莞深' | merge_data$F_ava > 0.99, ]
merge_data <- merge_data[merge_data$city != '广佛莞深' | merge_data$F_ava > 0.9, ]

merge_data <- merge_data[,c('ID','city','date','radius',"ele", "temave", "temmax", "temmin", "wsave", "dist",
                            "f_abund", "g_abund", "F_impervious")]

library(dplyr)
library(purrr)
library(broom)
library(tibble)

# 1. 需要差分的列（你指定的列）
diff_vars <- c("ele", "temave", "temmax", "temmin", 
               "wsave", "dist", "f_abund", "g_abund", "F_impervious")

# 2. 稳定版两两差分函数：统一 ID 类型为 numeric，输出列结构固定
pairwise_diff <- function(df) {
  if (nrow(df) < 2) {
    # 空 tibble，列名固定，数值列全 numeric
    coln <- c("ID1", "ID2", diff_vars)
    empty_df <- as_tibble(setNames(replicate(length(coln), 
                                             numeric(0), 
                                             simplify = FALSE), coln))
    return(empty_df)
  }
  
  # 所有组合
  combs <- combn(df$ID, 2)
  
  # 生成差分
  diffs <- map_dfr(1:ncol(combs), function(i) {
    id1 <- combs[1, i]
    id2 <- combs[2, i]
    
    row1 <- df %>% filter(ID == id1) %>% slice(1)
    row2 <- df %>% filter(ID == id2) %>% slice(1)
    
    dif <- row1[diff_vars] - row2[diff_vars]
    names(dif) <- diff_vars   # 保证列名一致
    
    tibble(
      ID1 = as.numeric(id1),
      ID2 = as.numeric(id2),
      !!!dif
    )
  })
  
  return(diffs)
}

# 3. 差分：按 city + radius + date 分组
diff_data <- merge_data %>%
  group_by(city, radius, date) %>%
  group_modify(~ pairwise_diff(.x)) %>%
  ungroup()
diff_data[abs(diff_data$temave) > 900000,'temave'] <- NA

# 添加预测值列
diff_data$pred <- NA
diff_data$city <- gsub('北京','Beijing',diff_data$city)
diff_data$city <- gsub('广佛莞深','MCPRD',diff_data$city)
diff_data$city <- gsub('上海','Shanghai',diff_data$city)

########################## 相关性图

fig2_data <- diff_data[diff_data$radius == '5000',c('f_abund','g_abund','ele','temave','city','dist','wsave')]
fig2_data <- reshape2::melt(fig2_data,id.vars=c('temave','city'),variable.name = "x_type",value.name="x_value")
fig2_data$x_type <- gsub('f_abund','△For',fig2_data$x_type)
fig2_data$x_type <- gsub('g_abund','△Gra',fig2_data$x_type)
fig2_data$x_type <- gsub('ele','△Ele',fig2_data$x_type)
fig2_data$x_type <- gsub('dist','△Distance',fig2_data$x_type)
fig2_data$x_type <- gsub('wsave','△U2',fig2_data$x_type)


png(file='E:/论文/量化植被降温作用/画图/fig2-1-R1-1.png',width=1500,height=1500)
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
        panel.spacing.y = unit(1, "cm"),
        strip.background = element_blank())+
  facet_grid(x_type~city,scales = 'free')
p2
dev.off()



# 4. 回归分析并输出汇总表
#    模型： temave ~ ele + dist + f_abund + g_abund + F_impervious
# 回归汇总（每个 city+radius 一组）
# 初始化存储列表
library(ggplot2)
library(ggpointdensity)
library(car)  # 计算VIF用
library(dplyr)

########### temave
# 假设你的数据框名为diff_data
# 初始化存储变量
r2_list <- NULL
adj_r2_list <- NULL  # 新增：存储调整后的R²
coef_list <- list()
rmse_list <- NULL
n_list <- NULL
p_list <- list()
vif_list <- list()

# 初始化pred列为NA
diff_data$pred <- NA

# 获取所有城市-半径组合
city_radius_combinations <- diff_data %>% 
  dplyr::select(city, radius) %>% 
  distinct() %>%
  arrange(city, radius)

print(paste("共有", nrow(city_radius_combinations), "个城市-半径组合"))

# 遍历每个城市-半径组合
for (i in 1:nrow(city_radius_combinations)) {
  current_city <- city_radius_combinations$city[i]
  current_radius <- city_radius_combinations$radius[i]
  
  # 提取当前组合的数据
  tmp1 <- diff_data[diff_data$city == current_city & diff_data$radius == current_radius, ]
  
  # # 根据城市选择变量和清理数据
  # if (current_city == "Shanghai") {
  #   required_vars <- c("temave", "g_abund", "ele")
  #   regression_formula <- temave ~ g_abund + ele
  # } else {
  #   required_vars <- c("temave", "f_abund", "g_abund", "ele")
  #   regression_formula <- temave ~ f_abund + g_abund + ele
  # }
  
  # 根据城市选择变量和清理数据
  if (current_city == "Shanghai") {
    required_vars <- c("temave", "g_abund", "ele","wsave","dist")#,"F_impervious")
    regression_formula <- temave ~ g_abund + ele + wsave + dist# + F_impervious
  } else {
    required_vars <- c("temave", "f_abund", "g_abund", "ele","wsave","dist")#,"F_impervious")
    regression_formula <- temave ~ f_abund + g_abund + ele + wsave + dist# + F_impervious
  }
  
  # 找到完整数据的行索引
  valid_indices <- complete.cases(tmp1[, required_vars])
  tmp1_clean <- tmp1[valid_indices, ]
  
  # 检查样本量是否足够
  if (nrow(tmp1_clean) < 5) {
    print(paste("城市", current_city, "半径", current_radius, "样本量不足，跳过"))
    next
  }
  
  # 构建回归模型
  mlr_tmp <- lm(regression_formula, data = tmp1_clean)
  
  # 提取统计信息
  fit_summary <- summary(mlr_tmp)
  
  # 创建组合标识
  combination_id <- paste0(current_city, "_", current_radius, "m")
  
  # 存储统计信息
  r2_list <- append(r2_list, fit_summary$r.squared)
  adj_r2_list <- append(adj_r2_list, fit_summary$adj.r.squared)  # 新增这行
  coef_list[[combination_id]] <- mlr_tmp$coefficients
  rmse_list <- append(rmse_list, sqrt(mean(fit_summary$residuals^2)))
  n_list <- append(n_list, nrow(tmp1_clean))
  p_list[[combination_id]] <- round(fit_summary$coef[, 4], 5)
  
  # 计算VIF（如果变量数量大于1）
  if (length(mlr_tmp$coefficients) > 2) {
    vif_values <- tryCatch(car::vif(mlr_tmp), error = function(e) NA)
    vif_list[[combination_id]] <- vif_values
  }
  
  # 计算预测值
  pred_values <- predict(mlr_tmp, tmp1_clean)
  
  # 正确地将预测值赋值回原数据
  # 找到原始数据中对应当前城市和半径的行
  original_indices <- which(diff_data$city == current_city & diff_data$radius == current_radius)
  # 从这些行中找到有完整数据的行
  valid_original_indices <- original_indices[valid_indices]
  
  # 将预测值赋值到正确的位置
  diff_data[valid_original_indices, "pred"] <- pred_values
  
  print(paste("完成:", current_city, current_radius, "m, 样本数:", nrow(tmp1_clean), 
              "R²:", round(fit_summary$r.squared, 3)))
}

# 准备绘图数据（只包含有预测值的数据）
plot_data <- diff_data[!is.na(diff_data$pred), ]

# 过滤异常值
plot_data <- plot_data[plot_data$pred < 100, ]

# 基于实际绘图数据重新计算统计指标，确保标签与图形数据对应
library(dplyr)
plot_summary <- plot_data %>%
  group_by(city, radius) %>%
  dplyr::summarise(
    n = n(),
    r2 = cor(temave, pred, use = "complete.obs")^2,
    rmse = sqrt(mean((temave - pred)^2, na.rm = TRUE)),
    .groups = 'drop'
  )

# 添加调整后的R²到plot_summary
# 首先创建valid_combinations列表
valid_combinations <- names(coef_list)
plot_summary$adj_r2 <- NA

# 通过匹配combination_id来获取调整后的R²
for (i in 1:nrow(plot_summary)) {
  current_city <- plot_summary$city[i]
  current_radius <- plot_summary$radius[i]
  combination_id <- paste0(current_city, "_", current_radius, "m")
  
  # 找到对应的调整后R²值
  idx <- which(valid_combinations == combination_id)
  if (length(idx) > 0) {
    plot_summary$adj_r2[i] <- adj_r2_list[idx]
  }
}

# 创建标签，使用调整后的R²
plot_summary <- plot_summary %>%
  dplyr::mutate(
    adj_r2_label = paste0('Adj R²=', round(adj_r2, 2)),  # 使用调整后的R²
    rmse_label = paste0('RMSE=', round(rmse, 3), '°C'),
    n_label = paste0('n=', n)
  )

# 检查数据范围并设置坐标轴
data_range_x <- range(plot_data$pred, na.rm = TRUE)
data_range_y <- range(plot_data$temave, na.rm = TRUE)
axis_min <- min(c(data_range_x, data_range_y)) - 0.5
axis_max <- max(c(data_range_x, data_range_y)) + 0.5

# 定义城市顺序
city_order <- c("Beijing",  "MCPRD","Shanghai")
diff_data$city <- factor(diff_data$city, levels = city_order)
plot_data$city <- factor(plot_data$city, levels = city_order)
plot_summary$city <- factor(plot_summary$city, levels = city_order)

# 定义半径顺序（从大到小）
radius_order <- c("5000", "2000", "1000", "500", "200", "100")
diff_data$radius <- factor(diff_data$radius, levels = radius_order, ordered = TRUE)
plot_data$radius <- factor(plot_data$radius, levels = radius_order, ordered = TRUE)
plot_summary$radius <- factor(plot_summary$radius, levels = radius_order, ordered = TRUE)

# 创建新的组合变量，用于分面
comb_levels <- c()
for (c in city_order) {
  for (r in radius_order) {
    comb_levels <- c(comb_levels, paste(c, r, "m"))
  }
}

diff_data$city_radius <- factor(paste(diff_data$city, diff_data$radius, "m"),
                                levels = comb_levels, ordered = TRUE)

# 加载必要的包
library(ggplot2)
library(ggpointdensity)

# 绘图
png(file = 'E:/论文/量化植被降温作用/画图/fig3-1-Tave-radius.png', width = 1300, height = 1800)

p2 <- ggplot(data = plot_data[plot_data$radius != '5000',], aes(x = pred, y = temave)) + 
  geom_pointdensity(size = 2) + 
  scale_color_gradientn('Point counts', colours = rev(palette)) +
  geom_abline(intercept = 0, slope = 1) + 
  ylim(-7, 7) + 
  xlim(-7, 7) +
  xlab('SIM △Tave (°C)') + 
  ylab('OBS △Tave (°C)') +
  theme(
    panel.background = element_rect(fill = 'white'),
    panel.grid.major = element_blank(),
    panel.border = element_rect(fill = NA, color = "black", size = 0.8, linetype = "solid"),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = 20),
    axis.text.y = element_text(size = 20),
    axis.title.x = element_text(size = 25),
    axis.title.y = element_text(size = 25),
    legend.title = element_text(size = 25),
    legend.text = element_text(size = 20),
    legend.key.height = unit(30, 'pt'),
    legend.key.width = unit(200, 'pt'),
    legend.position = 'bottom',
    plot.title = element_text(hjust = 0.5, size = 30),
    strip.text = element_text(size = 20),
    strip.background = element_blank()
  ) +
  geom_text(data = plot_summary[plot_summary$radius != '5000',], 
            x = 3.5, y = -7 + 4.5, 
            aes(label = n_label), size = 7, hjust = 0) +
  geom_text(data = plot_summary[plot_summary$radius != '5000',], 
            x = 3.5, y = -7 + 2.5, 
            aes(label = adj_r2_label), size = 7, hjust = 0) +
  geom_text(data = plot_summary[plot_summary$radius != '5000',], 
            x = 2, y = -7 + 0.5, 
            aes(label = rmse_label), size = 7, hjust = 0) +
  facet_wrap(~radius~city, ncol = 3)

print(p2)
dev.off()

png(file = 'E:/论文/量化植被降温作用/画图/fig3-1-Tave-5000.png', width = 1920, height = 930)

p2 <- ggplot(data = plot_data[plot_data$radius == '5000',], aes(x = pred, y = temave)) + 
  geom_pointdensity(size = 2) + 
  scale_color_gradientn('Point counts', colours = rev(palette)) +
  geom_abline(intercept = 0, slope = 1) + 
  ylim(-7, 7) + 
  xlim(-7, 7) +
  xlab('SIM △Tave (°C)') + 
  ylab('OBS △Tave (°C)') +
  theme(
    panel.background = element_rect(fill = 'white'),
    panel.grid.major = element_blank(),
    panel.border = element_rect(fill = NA, color = "black", size = 0.8, linetype = "solid"),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    legend.title = element_text(size = 40),
    legend.text = element_text(size = 35),
    legend.key.height = unit(40, 'pt'),
    legend.key.width = unit(310, 'pt'),
    legend.position = 'bottom',
    plot.title = element_text(hjust = 0.5, size = 35),
    strip.text = element_text(size = 35),
    strip.background = element_blank()
  ) +
  geom_text(data = plot_summary[plot_summary$radius == '5000',], 
            x = 3, y = -7 + 3.5, 
            aes(label = n_label), size = 9, hjust = 0) +
  geom_text(data = plot_summary[plot_summary$radius == '5000',], 
            x = 3, y = -7 + 2.5, 
            aes(label = adj_r2_label), size = 9, hjust = 0) +
  geom_text(data = plot_summary[plot_summary$radius == '5000',], 
            x = 1.5, y = -7 + 1.5, 
            aes(label = rmse_label), size = 9, hjust = 0) +
  facet_wrap(~city, ncol = 3)

print(p2)
dev.off()

# 输出统计摘要
print("=== 回归分析结果摘要 ===")
for (i in 1:length(valid_combinations)) {
  combo <- valid_combinations[i]
  print(paste("组合:", combo))
  print(paste("  样本数:", n_list[i]))
  print(paste("  R²:", round(r2_list[i], 3)))
  print(paste("  调整后R²:", round(adj_r2_list[i], 3)))  # 新增这行
  print(paste("  RMSE:", round(rmse_list[i], 3)))
  print(paste("  回归系数:", paste(names(coef_list[[combo]]), "=", round(coef_list[[combo]], 5), collapse = ", ")))
  print(paste("  显著性水平:", paste(names(p_list[[combo]]), "=", p_list[[combo]], collapse = ", ")))
  if (!is.null(vif_list[[combo]]) && !all(is.na(vif_list[[combo]]))) {
    print(paste("  VIF:", paste(names(vif_list[[combo]]), "=", round(vif_list[[combo]], 2), collapse = ", ")))
  }
  print("---")
}

# Extract city and radius information for the summary
city_from_combo <- city_radius_combinations$city
radius_from_combo <- city_radius_combinations$radius

# 保存统计结果到CSV
results_summary <- data.frame(
  City = city_from_combo,
  Radius = radius_from_combo,
  Sample_Size = n_list,
  R_squared = round(r2_list, 3),
  Adj_R_squared = round(adj_r2_list, 3),  # 新增调整后的R²
  RMSE = round(rmse_list, 3)
)


# 添加回归系数、显著性和VIF列
for (combo in valid_combinations) {
  coefs <- coef_list[[combo]]
  p_vals <- p_list[[combo]]
  vif_vals <- vif_list[[combo]]
  
  # 为每个回归系数创建列
  for (coef_name in names(coefs)) {
    # 创建系数列名
    coef_col_name <- paste0("Coef_", coef_name)
    # 创建显著性列名
    p_col_name <- paste0("P_value_", coef_name)
    # 创建显著性标记列名
    sig_col_name <- paste0("Sig_", coef_name)
    
    # 如果列不存在，先创建并填充NA
    if (!coef_col_name %in% names(results_summary)) {
      results_summary[[coef_col_name]] <- NA
      results_summary[[p_col_name]] <- NA
      results_summary[[sig_col_name]] <- ""
    }
    
    # 找到当前组合在results_summary中的行
    row_idx <- which(paste0(results_summary$City, "_", results_summary$Radius, "m") == combo)
    
    # 填充系数值 - 使用sprintf确保保留8位小数
    results_summary[row_idx, coef_col_name] <- sprintf("%.8f", coefs[coef_name])
    
    # 填充p值 - 使用sprintf确保保留8位小数
    results_summary[row_idx, p_col_name] <- sprintf("%.8f", p_vals[coef_name])
    
    # 根据p值添加显著性标记（添加NA检查）
    p_val <- p_vals[coef_name]
    
    # 检查p_val是否为NA或NULL
    if (is.na(p_val) || is.null(p_val)) {
      sig_mark <- "NA"
    } else if (p_val < 0.001) {
      sig_mark <- "***"
    } else if (p_val < 0.01) {
      sig_mark <- "**"
    } else if (p_val < 0.05) {
      sig_mark <- "*"
    } else if (p_val < 0.1) {
      sig_mark <- "."
    } else {
      sig_mark <- ""
    }
    results_summary[row_idx, sig_col_name] <- sig_mark
  }
  
  # 添加VIF值（跳过截距项）
  if (!is.null(vif_vals) && !all(is.na(vif_vals))) {
    for (var_name in names(vif_vals)) {
      # 创建VIF列名
      vif_col_name <- paste0("VIF_", var_name)
      
      # 如果VIF列不存在，先创建并填充NA
      if (!vif_col_name %in% names(results_summary)) {
        results_summary[[vif_col_name]] <- NA
      }
      
      # 找到当前组合在results_summary中的行
      row_idx <- which(paste0(results_summary$City, "_", results_summary$Radius, "m") == combo)
      
      # 填充VIF值 - 使用sprintf确保保留8位小数
      results_summary[row_idx, vif_col_name] <- sprintf("%.8f", vif_vals[var_name])
    }
  }
}

# 同时修改基本统计信息的格式，确保一致性
results_summary$R_squared <- sprintf("%.8f", as.numeric(results_summary$R_squared))
results_summary$Adj_R_squared <- sprintf("%.8f", as.numeric(results_summary$Adj_R_squared))
results_summary$RMSE <- sprintf("%.8f", as.numeric(results_summary$RMSE))

# 重新排列列的顺序，让基本信息在前面
basic_cols <- c("City", "Radius", "Sample_Size", "R_squared", "Adj_R_squared", "RMSE")
coef_cols <- names(results_summary)[grepl("^Coef_", names(results_summary))]
p_cols <- names(results_summary)[grepl("^P_value_", names(results_summary))]
sig_cols <- names(results_summary)[grepl("^Sig_", names(results_summary))]
vif_cols <- names(results_summary)[grepl("^VIF_", names(results_summary))]

# 按变量名排序各类列
coef_cols <- coef_cols[order(gsub("Coef_", "", coef_cols))]
p_cols <- p_cols[order(gsub("P_value_", "", p_cols))]
sig_cols <- sig_cols[order(gsub("Sig_", "", sig_cols))]
vif_cols <- vif_cols[order(gsub("VIF_", "", vif_cols))]

results_summary <- results_summary[, c(basic_cols, coef_cols, p_cols, sig_cols, vif_cols)]
results_summary <- results_summary[, c('City','Radius','Sample_Size','Adj_R_squared','Coef_dist',
                                       'Coef_ele','Coef_f_abund','Coef_g_abund','Coef_wsave',
                                       'Sig_dist','Sig_ele','Sig_f_abund','Sig_g_abund','Sig_wsave',
                                       'VIF_dist','VIF_ele','VIF_f_abund','VIF_g_abund','VIF_wsave')]
# 使用write.csv时设置更多参数确保数值格式
write.csv(results_summary, 
          "E:/论文/量化植被降温作用/画图数据/regression_results_summary_temave_var.csv", 
          row.names = FALSE,
          quote = FALSE,  # 不给数值加引号
          na = "")        # NA值显示为空

print("统计结果已保存到 E:/论文/量化植被降温作用/画图数据/regression_results_summary_temave_var.csv")

# 格式化 Adj_R_squared 为两位小数
results_summary$Adj_R_squared <- sprintf("%.2f", as.numeric(results_summary$Adj_R_squared))

# 格式化 VIF 列为两位小数
vif_cols <- c('VIF_dist', 'VIF_ele', 'VIF_f_abund', 'VIF_g_abund', 'VIF_wsave')
for (col in vif_cols) {
  if (col %in% names(results_summary)) {
    results_summary[[col]] <- ifelse(is.na(results_summary[[col]]) | results_summary[[col]] == "<NA>", 
                                     NA, 
                                     sprintf("%.2f", as.numeric(results_summary[[col]])))
  }
}

# 修正后的函数：将数值转换为3位有效数字的格式
format_significant <- function(x, sig_digits = 3) {
  # 首先检查是否为NA或字符"<NA>"
  if (is.na(x) || (is.character(x) && x == "<NA>")) return(NA)
  
  # 尝试转换为数值
  x_num <- suppressWarnings(as.numeric(x))
  
  # 如果转换失败，返回NA
  if (is.na(x_num)) return(NA)
  
  # 如果是0，返回特定格式
  if (x_num == 0) return("0.00")
  
  # 计算需要的小数位数
  exp_val <- floor(log10(abs(x_num)))
  decimal_places <- sig_digits - 1 - exp_val
  
  if (decimal_places >= 0 && exp_val >= -2 && exp_val <= 2) {
    # 使用普通格式
    sprintf(paste0("%.", decimal_places, "f"), x_num)
  } else {
    # 使用科学计数法
    sprintf(paste0("%.", sig_digits-1, "e"), x_num)
  }
}

# 合并系数和显著性符号
coef_cols <- c('Coef_dist', 'Coef_ele', 'Coef_f_abund', 'Coef_g_abund', 'Coef_wsave')
sig_cols <- c('Sig_dist', 'Sig_ele', 'Sig_f_abund', 'Sig_g_abund', 'Sig_wsave')

for (i in 1:length(coef_cols)) {
  coef_col <- coef_cols[i]
  sig_col <- sig_cols[i]
  
  if (coef_col %in% names(results_summary) && sig_col %in% names(results_summary)) {
    # 创建新的合并列
    results_summary[[coef_col]] <- mapply(function(coef_val, sig_val) {
      # 首先检查coef_val是否为NA或"<NA>"
      if (is.na(coef_val) || (is.character(coef_val) && coef_val == "<NA>")) return(NA)
      
      # 格式化系数为3位有效数字
      formatted_coef <- format_significant(coef_val, 3)
      
      # 如果格式化失败，返回NA
      if (is.na(formatted_coef)) return(NA)
      
      # 添加显著性符号作为上标
      if (!is.na(sig_val) && sig_val != "" && sig_val != "NA") {
        paste0(formatted_coef, "^", sig_val)
      } else {
        formatted_coef
      }
    }, results_summary[[coef_col]], results_summary[[sig_col]], SIMPLIFY = TRUE)
  }
}

# 删除原来的显著性列（可选）
results_summary <- results_summary[, !names(results_summary) %in% sig_cols]

# 重新排列列的顺序
basic_cols <- c("City", "Radius", "Sample_Size", "Adj_R_squared")
coef_cols_new <- names(results_summary)[grepl("^Coef_", names(results_summary))]
vif_cols_new <- names(results_summary)[grepl("^VIF_", names(results_summary))]
other_cols <- setdiff(names(results_summary), c(basic_cols, coef_cols_new, vif_cols_new))

results_summary <- results_summary[, c(basic_cols, coef_cols_new, vif_cols_new, other_cols)]

# 保存结果
write.csv(results_summary, 
          "E:/论文/量化植被降温作用/画图数据/regression_results_summary_temave_var_formatted.csv", 
          row.names = FALSE,
          quote = FALSE,
          na = "")

print("格式化后的统计结果已保存")
print(head(results_summary))

########### temave-cv
# 初始化存储列表
cv_r2_list <- NULL
cv_adj_r2_list <- NULL
cv_coef_list <- list()
cv_rmse_list <- NULL
cv_n_list <- NULL
cv_p_list <- list()
cv_vif_list <- list()

# 初始化10折交叉验证的预测值列
diff_data$cv_pred <- NA

# 提取radius==5000的数据
radius_5000_data <- diff_data[diff_data$radius == 5000, ]

# 获取3个城市
cities <- c("Beijing", "MCPRD", "Shanghai")

print("开始10折交叉验证建模...")

# 对每个城市进行10折交叉验证
for (city in cities) {
  print(paste("处理城市:", city))
  
  # 提取当前城市的数据
  city_data <- radius_5000_data[radius_5000_data$city == city, ]
  
  # # 根据城市选择变量和清理数据
  # if (current_city == "Shanghai") {
  #   required_vars <- c("temave", "g_abund", "ele")
  #   regression_formula <- temave ~ g_abund + ele
  # } else {
  #   required_vars <- c("temave", "f_abund", "g_abund", "ele")
  #   regression_formula <- temave ~ f_abund + g_abund + ele
  # }
  
  # 根据城市选择变量和清理数据
  if (current_city == "Shanghai") {
    required_vars <- c("temave", "g_abund", "ele","wsave","dist")#,"F_impervious")
    regression_formula <- temave ~ g_abund + ele + wsave + dist# + F_impervious
  } else {
    required_vars <- c("temave", "f_abund", "g_abund", "ele","wsave","dist")#,"F_impervious")
    regression_formula <- temave ~ f_abund + g_abund + ele + wsave + dist# + F_impervious
  }
  
  # 清理数据
  valid_indices <- complete.cases(city_data[, required_vars])
  city_clean <- city_data[valid_indices, ]
  
  # 检查样本量
  if (nrow(city_clean) < 20) {
    print(paste("城市", city, "样本量不足进行10折交叉验证，跳过"))
    next
  }
  
  # 设置10折交叉验证
  set.seed(123)  # 设置随机种子以确保结果可重复
  folds <- createFolds(city_clean$temave, k = 10, list = TRUE, returnTrain = FALSE)
  
  # 存储每折的结果
  fold_predictions <- rep(NA, nrow(city_clean))
  fold_r2 <- NULL
  fold_adj_r2 <- NULL
  fold_rmse <- NULL
  fold_coefs <- list()
  fold_p_values <- list()
  fold_vif <- list()
  
  # 进行10折交叉验证
  for (fold_idx in 1:length(folds)) {
    test_indices <- folds[[fold_idx]]
    train_indices <- setdiff(1:nrow(city_clean), test_indices)
    
    # 训练集和测试集
    train_data <- city_clean[train_indices, ]
    test_data <- city_clean[test_indices, ]
    
    # 训练模型
    tryCatch({
      fold_model <- lm(regression_formula, data = train_data)
      fold_summary <- summary(fold_model)
      
      # 预测测试集
      fold_pred <- predict(fold_model, test_data)
      fold_predictions[test_indices] <- fold_pred
      
      # 计算当前折的指标
      fold_r2 <- append(fold_r2, fold_summary$r.squared)
      fold_adj_r2 <- append(fold_adj_r2, fold_summary$adj.r.squared)
      
      # 计算测试集RMSE
      test_rmse <- sqrt(mean((test_data$temave - fold_pred)^2))
      fold_rmse <- append(fold_rmse, test_rmse)
      
      # 存储系数和p值
      fold_coefs[[fold_idx]] <- fold_model$coefficients
      fold_p_values[[fold_idx]] <- fold_summary$coef[, 4]
      
      # 计算VIF
      if (length(fold_model$coefficients) > 2) {
        vif_values <- tryCatch(car::vif(fold_model), error = function(e) NA)
        fold_vif[[fold_idx]] <- vif_values
      }
      
    }, error = function(e) {
      print(paste("第", fold_idx, "折建模失败:", e$message))
    })
  }
  
  # 计算整体交叉验证指标
  overall_r2 <- cor(city_clean$temave, fold_predictions, use = "complete.obs")^2
  overall_rmse <- sqrt(mean((city_clean$temave - fold_predictions)^2, na.rm = TRUE))
  
  # 使用全部数据拟合最终模型来获取调整后R²和其他统计信息
  final_model <- lm(regression_formula, data = city_clean)
  final_summary <- summary(final_model)
  
  # 创建组合标识
  combination_id <- paste0(city, "_5000m_CV")
  
  # 存储交叉验证结果
  cv_r2_list <- append(cv_r2_list, overall_r2)
  cv_adj_r2_list <- append(cv_adj_r2_list, final_summary$adj.r.squared)
  cv_coef_list[[combination_id]] <- final_model$coefficients
  cv_rmse_list <- append(cv_rmse_list, overall_rmse)
  cv_n_list <- append(cv_n_list, nrow(city_clean))
  cv_p_list[[combination_id]] <- round(final_summary$coef[, 4], 5)
  
  # 计算VIF
  if (length(final_model$coefficients) > 2) {
    vif_values <- tryCatch(car::vif(final_model), error = function(e) NA)
    cv_vif_list[[combination_id]] <- vif_values
  }
  
  # 将交叉验证预测值赋值回原数据
  original_indices <- which(diff_data$city == city & diff_data$radius == 5000)
  valid_original_indices <- original_indices[valid_indices]
  diff_data[valid_original_indices, "cv_pred"] <- fold_predictions
  
  print(paste("完成城市", city, "10折交叉验证"))
  print(paste("  样本数:", nrow(city_clean)))
  print(paste("  交叉验证R²:", round(overall_r2, 3)))
  print(paste("  调整后R²:", round(final_summary$adj.r.squared, 3)))
  print(paste("  交叉验证RMSE:", round(overall_rmse, 3)))
  print(paste("  平均折内RMSE:", round(mean(fold_rmse, na.rm = TRUE), 3)))
  print("---")
}

# 准备交叉验证绘图数据
cv_plot_data <- diff_data[!is.na(diff_data$cv_pred) & diff_data$radius == 5000, ]

# 过滤异常值
cv_plot_data <- cv_plot_data[cv_plot_data$cv_pred < 100, ]

# 计算交叉验证的绘图统计指标
cv_plot_summary <- cv_plot_data %>%
  group_by(city) %>%
  dplyr::summarise(
    n = n(),
    r2 = cor(temave, cv_pred, use = "complete.obs")^2,
    rmse = sqrt(mean((temave - cv_pred)^2, na.rm = TRUE)),
    .groups = 'drop'
  )

# 添加调整后的R²到cv_plot_summary
valid_cv_combinations <- names(cv_coef_list)
cv_plot_summary$adj_r2 <- NA

for (i in 1:nrow(cv_plot_summary)) {
  current_city <- cv_plot_summary$city[i]
  combination_id <- paste0(current_city, "_5000m_CV")
  
  idx <- which(valid_cv_combinations == combination_id)
  if (length(idx) > 0) {
    cv_plot_summary$adj_r2[i] <- cv_adj_r2_list[idx]
  }
}

# 创建标签
cv_plot_summary <- cv_plot_summary %>%
  dplyr::mutate(
    adj_r2_label = paste0('Adj R²=', round(adj_r2, 2)),
    rmse_label = paste0('RMSE=', round(rmse, 3), '°C'),
    n_label = paste0('n=', n)
  )

# 设置因子顺序
city_order <- c("Beijing", "MCPRD", "Shanghai")
cv_plot_data$city <- factor(cv_plot_data$city, levels = city_order)
cv_plot_summary$city <- factor(cv_plot_summary$city, levels = city_order)

# 交叉验证结果可视化
png(file = 'E:/论文/量化植被降温作用/画图/fig3-CV-5000m.png', width = 1920, height = 930)

p_cv <- ggplot(data = cv_plot_data, aes(x = cv_pred, y = temave)) + 
  geom_pointdensity(size = 2) + 
  scale_color_gradientn('Point counts', colours = rev(palette)) +
  geom_abline(intercept = 0, slope = 1) + 
  ylim(-7, 7) + 
  xlim(-7, 7) +
  xlab('10-Fold CV SIM △Tave (°C)') + 
  ylab('OBS △Tave (°C)') +
  theme(
    panel.background = element_rect(fill = 'white'),
    panel.grid.major = element_blank(),
    panel.border = element_rect(fill = NA, color = "black", size = 0.8, linetype = "solid"),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    legend.title = element_text(size = 40),
    legend.text = element_text(size = 35),
    legend.key.height = unit(40, 'pt'),
    legend.key.width = unit(310, 'pt'),
    legend.position = 'bottom',
    plot.title = element_text(hjust = 0.5, size = 35),
    strip.text = element_text(size = 35),
    strip.background = element_blank()
  ) +
  geom_text(data = cv_plot_summary, 
            x = 3, y = -7 + 3.5, 
            aes(label = n_label), size = 9, hjust = 0) +
  geom_text(data = cv_plot_summary, 
            x = 3, y = -7 + 2.5, 
            aes(label = adj_r2_label), size =9, hjust = 0) +
  geom_text(data = cv_plot_summary, 
            x = 1.5, y = -7 + 1.5, 
            aes(label = rmse_label), size = 9, hjust = 0) +
  facet_wrap(~city, ncol = 3)

print(p_cv)
dev.off()





########### temmax
# 假设你的数据框名为diff_data
# 初始化存储变量
r2_list <- NULL
adj_r2_list <- NULL
coef_list <- list()
rmse_list <- NULL
n_list <- NULL
p_list <- list()
vif_list <- list()

# 初始化pred列为NA
diff_data$pred <- NA

# 获取所有城市-半径组合
city_radius_combinations <- diff_data %>% 
  dplyr::select(city, radius) %>% 
  distinct() %>%
  arrange(city, radius)

print(paste("共有", nrow(city_radius_combinations), "个城市-半径组合"))

# 遍历每个城市-半径组合
for (i in 1:nrow(city_radius_combinations)) {
  current_city <- city_radius_combinations$city[i]
  current_radius <- city_radius_combinations$radius[i]
  
  # 提取当前组合的数据
  tmp1 <- diff_data[diff_data$city == current_city & diff_data$radius == current_radius, ]
  
  # # 根据城市选择变量和清理数据
  # if (current_city == "Shanghai") {
  #   required_vars <- c("temave", "g_abund", "ele")
  #   regression_formula <- temave ~ g_abund + ele
  # } else {
  #   required_vars <- c("temave", "f_abund", "g_abund", "ele")
  #   regression_formula <- temave ~ f_abund + g_abund + ele
  # }
  
  # 根据城市选择变量和清理数据
  if (current_city == "Shanghai") {
    required_vars <- c("temmax", "g_abund", "ele","wsave","dist")#,"F_impervious")
    regression_formula <- temmax ~ g_abund + ele + wsave + dist# + F_impervious
  } else {
    required_vars <- c("temmax", "f_abund", "g_abund", "ele","wsave","dist")#,"F_impervious")
    regression_formula <- temmax ~ f_abund + g_abund + ele + wsave + dist# + F_impervious
  }
  
  # 找到完整数据的行索引
  valid_indices <- complete.cases(tmp1[, required_vars])
  tmp1_clean <- tmp1[valid_indices, ]
  
  # 检查样本量是否足够
  if (nrow(tmp1_clean) < 5) {
    print(paste("城市", current_city, "半径", current_radius, "样本量不足，跳过"))
    next
  }
  
  # 构建回归模型
  mlr_tmp <- lm(regression_formula, data = tmp1_clean)
  
  # 提取统计信息
  fit_summary <- summary(mlr_tmp)
  
  # 创建组合标识
  combination_id <- paste0(current_city, "_", current_radius, "m")
  
  # 存储统计信息
  r2_list <- append(r2_list, fit_summary$r.squared)
  adj_r2_list <- append(adj_r2_list, fit_summary$adj.r.squared)  # 新增这行
  coef_list[[combination_id]] <- mlr_tmp$coefficients
  rmse_list <- append(rmse_list, sqrt(mean(fit_summary$residuals^2)))
  n_list <- append(n_list, nrow(tmp1_clean))
  p_list[[combination_id]] <- round(fit_summary$coef[, 4], 5)
  
  # 计算VIF（如果变量数量大于1）
  if (length(mlr_tmp$coefficients) > 2) {
    vif_values <- tryCatch(car::vif(mlr_tmp), error = function(e) NA)
    vif_list[[combination_id]] <- vif_values
  }
  
  # 计算预测值
  pred_values <- predict(mlr_tmp, tmp1_clean)
  
  # 正确地将预测值赋值回原数据
  # 找到原始数据中对应当前城市和半径的行
  original_indices <- which(diff_data$city == current_city & diff_data$radius == current_radius)
  # 从这些行中找到有完整数据的行
  valid_original_indices <- original_indices[valid_indices]
  
  # 将预测值赋值到正确的位置
  diff_data[valid_original_indices, "pred"] <- pred_values
  
  print(paste("完成:", current_city, current_radius, "m, 样本数:", nrow(tmp1_clean), 
              "R²:", round(fit_summary$r.squared, 3)))
}

# 准备绘图数据（只包含有预测值的数据）
plot_data <- diff_data[!is.na(diff_data$pred), ]

# 过滤异常值
plot_data <- plot_data[plot_data$pred < 100, ]

# 基于实际绘图数据重新计算统计指标，确保标签与图形数据对应
library(dplyr)
plot_summary <- plot_data %>%
  group_by(city, radius) %>%
  dplyr::summarise(
    n = n(),
    r2 = cor(temave, pred, use = "complete.obs")^2,
    rmse = sqrt(mean((temave - pred)^2, na.rm = TRUE)),
    .groups = 'drop'
  )

# 添加调整后的R²到plot_summary
# 首先创建valid_combinations列表
valid_combinations <- names(coef_list)
plot_summary$adj_r2 <- NA

# 通过匹配combination_id来获取调整后的R²
for (i in 1:nrow(plot_summary)) {
  current_city <- plot_summary$city[i]
  current_radius <- plot_summary$radius[i]
  combination_id <- paste0(current_city, "_", current_radius, "m")
  
  # 找到对应的调整后R²值
  idx <- which(valid_combinations == combination_id)
  if (length(idx) > 0) {
    plot_summary$adj_r2[i] <- adj_r2_list[idx]
  }
}

# 创建标签，使用调整后的R²
plot_summary <- plot_summary %>%
  dplyr::mutate(
    adj_r2_label = paste0('Adj R²=', round(adj_r2, 2)),  # 使用调整后的R²
    rmse_label = paste0('RMSE=', round(rmse, 3), '°C'),
    n_label = paste0('n=', n)
  )

# 检查数据范围并设置坐标轴
data_range_x <- range(plot_data$pred, na.rm = TRUE)
data_range_y <- range(plot_data$temmax, na.rm = TRUE)
axis_min <- min(c(data_range_x, data_range_y)) - 0.5
axis_max <- max(c(data_range_x, data_range_y)) + 0.5

# 定义城市顺序
city_order <- c("Beijing",  "MCPRD","Shanghai")
diff_data$city <- factor(diff_data$city, levels = city_order)
plot_data$city <- factor(plot_data$city, levels = city_order)
plot_summary$city <- factor(plot_summary$city, levels = city_order)

# 定义半径顺序（从大到小）
radius_order <- c("5000", "2000", "1000", "500", "200", "100")
diff_data$radius <- factor(diff_data$radius, levels = radius_order, ordered = TRUE)
plot_data$radius <- factor(plot_data$radius, levels = radius_order, ordered = TRUE)
plot_summary$radius <- factor(plot_summary$radius, levels = radius_order, ordered = TRUE)

# 创建新的组合变量，用于分面
comb_levels <- c()
for (c in city_order) {
  for (r in radius_order) {
    comb_levels <- c(comb_levels, paste(c, r, "m"))
  }
}

diff_data$city_radius <- factor(paste(diff_data$city, diff_data$radius, "m"),
                                levels = comb_levels, ordered = TRUE)

# 加载必要的包
library(ggplot2)
library(ggpointdensity)

# 绘图
png(file = 'E:/论文/量化植被降温作用/画图/fig3-1-Tmax-radius.png', width = 1300, height = 1800)

p2 <- ggplot(data = plot_data, aes(x = pred, y = temmax)) + 
  geom_pointdensity(size = 2) + 
  scale_color_gradientn('Point counts', colours = rev(palette)) +
  geom_abline(intercept = 0, slope = 1) + 
  ylim(-7, 7) + 
  xlim(-7, 7) +
  xlab('SIM △Tmax (°C)') + 
  ylab('OBS △Tmax (°C)') +
  theme(
    panel.background = element_rect(fill = 'white'),
    panel.grid.major = element_blank(),
    panel.border = element_rect(fill = NA, color = "black", size = 0.8, linetype = "solid"),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = 20),
    axis.text.y = element_text(size = 20),
    axis.title.x = element_text(size = 25),
    axis.title.y = element_text(size = 25),
    legend.title = element_text(size = 25),
    legend.text = element_text(size = 20),
    legend.key.height = unit(30, 'pt'),
    legend.key.width = unit(200, 'pt'),
    legend.position = 'bottom',
    plot.title = element_text(hjust = 0.5, size = 30),
    strip.text = element_text(size = 20),
    strip.background = element_blank()
  ) +
  geom_text(data = plot_summary, 
            x = 4, y = -7 + 4.5, 
            aes(label = n_label), size = 7, hjust = 0) +
  geom_text(data = plot_summary, 
            x = 4, y = -7 + 2.5, 
            aes(label = adj_r2_label), size = 7, hjust = 0) +
  geom_text(data = plot_summary, 
            x = 2, y = -7 + 0.5, 
            aes(label = rmse_label), size = 7, hjust = 0) +
  facet_wrap(~radius~city, ncol = 3)

print(p2)
dev.off()

# 输出统计摘要
print("=== 回归分析结果摘要 ===")
for (i in 1:length(valid_combinations)) {
  combo <- valid_combinations[i]
  print(paste("组合:", combo))
  print(paste("  样本数:", n_list[i]))
  print(paste("  R²:", round(r2_list[i], 3)))
  print(paste("  调整后R²:", round(adj_r2_list[i], 3)))  # 新增这行
  print(paste("  RMSE:", round(rmse_list[i], 3)))
  print(paste("  回归系数:", paste(names(coef_list[[combo]]), "=", round(coef_list[[combo]], 5), collapse = ", ")))
  print(paste("  显著性水平:", paste(names(p_list[[combo]]), "=", p_list[[combo]], collapse = ", ")))
  if (!is.null(vif_list[[combo]]) && !all(is.na(vif_list[[combo]]))) {
    print(paste("  VIF:", paste(names(vif_list[[combo]]), "=", round(vif_list[[combo]], 2), collapse = ", ")))
  }
  print("---")
}

# Extract city and radius information for the summary
city_from_combo <- city_radius_combinations$city
radius_from_combo <- city_radius_combinations$radius

# 保存统计结果到CSV
results_summary <- data.frame(
  City = city_from_combo,
  Radius = radius_from_combo,
  Sample_Size = n_list,
  R_squared = round(r2_list, 2),
  Adj_R_squared = round(adj_r2_list, 2),  # 新增调整后的R²
  RMSE = round(rmse_list, 2)
)

# 添加回归系数、显著性和VIF列
for (combo in valid_combinations) {
  coefs <- coef_list[[combo]]
  p_vals <- p_list[[combo]]
  vif_vals <- vif_list[[combo]]
  
  # 为每个回归系数创建列
  for (coef_name in names(coefs)) {
    # 创建系数列名
    coef_col_name <- paste0("Coef_", coef_name)
    # 创建显著性列名
    p_col_name <- paste0("P_value_", coef_name)
    # 创建显著性标记列名
    sig_col_name <- paste0("Sig_", coef_name)
    
    # 如果列不存在，先创建并填充NA
    if (!coef_col_name %in% names(results_summary)) {
      results_summary[[coef_col_name]] <- NA
      results_summary[[p_col_name]] <- NA
      results_summary[[sig_col_name]] <- ""
    }
    
    # 找到当前组合在results_summary中的行
    row_idx <- which(paste0(results_summary$City, "_", results_summary$Radius, "m") == combo)
    
    # 填充系数值 - 使用sprintf确保保留8位小数
    results_summary[row_idx, coef_col_name] <- sprintf("%.8f", coefs[coef_name])
    
    # 填充p值 - 使用sprintf确保保留8位小数
    results_summary[row_idx, p_col_name] <- sprintf("%.8f", p_vals[coef_name])
    
    # 根据p值添加显著性标记（添加NA检查）
    p_val <- p_vals[coef_name]
    
    # 检查p_val是否为NA或NULL
    if (is.na(p_val) || is.null(p_val)) {
      sig_mark <- "NA"
    } else if (p_val < 0.001) {
      sig_mark <- "***"
    } else if (p_val < 0.01) {
      sig_mark <- "**"
    } else if (p_val < 0.05) {
      sig_mark <- "*"
    } else if (p_val < 0.1) {
      sig_mark <- "."
    } else {
      sig_mark <- ""
    }
    results_summary[row_idx, sig_col_name] <- sig_mark
  }
  
  # 添加VIF值（跳过截距项）
  if (!is.null(vif_vals) && !all(is.na(vif_vals))) {
    for (var_name in names(vif_vals)) {
      # 创建VIF列名
      vif_col_name <- paste0("VIF_", var_name)
      
      # 如果VIF列不存在，先创建并填充NA
      if (!vif_col_name %in% names(results_summary)) {
        results_summary[[vif_col_name]] <- NA
      }
      
      # 找到当前组合在results_summary中的行
      row_idx <- which(paste0(results_summary$City, "_", results_summary$Radius, "m") == combo)
      
      # 填充VIF值 - 使用sprintf确保保留8位小数
      results_summary[row_idx, vif_col_name] <- sprintf("%.8f", vif_vals[var_name])
    }
  }
}

# 同时修改基本统计信息的格式，确保一致性
results_summary$R_squared <- sprintf("%.8f", as.numeric(results_summary$R_squared))
results_summary$Adj_R_squared <- sprintf("%.8f", as.numeric(results_summary$Adj_R_squared))
results_summary$RMSE <- sprintf("%.8f", as.numeric(results_summary$RMSE))

# 重新排列列的顺序，让基本信息在前面
basic_cols <- c("City", "Radius", "Sample_Size", "R_squared", "Adj_R_squared", "RMSE")
coef_cols <- names(results_summary)[grepl("^Coef_", names(results_summary))]
p_cols <- names(results_summary)[grepl("^P_value_", names(results_summary))]
sig_cols <- names(results_summary)[grepl("^Sig_", names(results_summary))]
vif_cols <- names(results_summary)[grepl("^VIF_", names(results_summary))]

# 按变量名排序各类列
coef_cols <- coef_cols[order(gsub("Coef_", "", coef_cols))]
p_cols <- p_cols[order(gsub("P_value_", "", p_cols))]
sig_cols <- sig_cols[order(gsub("Sig_", "", sig_cols))]
vif_cols <- vif_cols[order(gsub("VIF_", "", vif_cols))]

results_summary <- results_summary[, c(basic_cols, coef_cols, p_cols, sig_cols, vif_cols)]
results_summary <- results_summary[, c('City','Radius','Sample_Size','Adj_R_squared','Coef_dist',
                                       'Coef_ele','Coef_f_abund','Coef_g_abund','Coef_wsave',
                                       'Sig_dist','Sig_ele','Sig_f_abund','Sig_g_abund','Sig_wsave',
                                       'VIF_dist','VIF_ele','VIF_f_abund','VIF_g_abund','VIF_wsave')]
# 使用write.csv时设置更多参数确保数值格式
write.csv(results_summary, 
          "E:/论文/量化植被降温作用/画图数据/regression_results_summary_temmax_var.csv", 
          row.names = FALSE,
          quote = FALSE,  # 不给数值加引号
          na = "")        # NA值显示为空

print("统计结果已保存到 E:/论文/量化植被降温作用/画图数据/regression_results_summary_temmax_var.csv")

# 格式化 Adj_R_squared 为两位小数
results_summary$Adj_R_squared <- sprintf("%.2f", as.numeric(results_summary$Adj_R_squared))

# 格式化 VIF 列为两位小数
vif_cols <- c('VIF_dist', 'VIF_ele', 'VIF_f_abund', 'VIF_g_abund', 'VIF_wsave')
for (col in vif_cols) {
  if (col %in% names(results_summary)) {
    results_summary[[col]] <- ifelse(is.na(results_summary[[col]]) | results_summary[[col]] == "<NA>", 
                                     NA, 
                                     sprintf("%.2f", as.numeric(results_summary[[col]])))
  }
}

# 修正后的函数：将数值转换为3位有效数字的格式
format_significant <- function(x, sig_digits = 3) {
  # 首先检查是否为NA或字符"<NA>"
  if (is.na(x) || (is.character(x) && x == "<NA>")) return(NA)
  
  # 尝试转换为数值
  x_num <- suppressWarnings(as.numeric(x))
  
  # 如果转换失败，返回NA
  if (is.na(x_num)) return(NA)
  
  # 如果是0，返回特定格式
  if (x_num == 0) return("0.00")
  
  # 计算需要的小数位数
  exp_val <- floor(log10(abs(x_num)))
  decimal_places <- sig_digits - 1 - exp_val
  
  if (decimal_places >= 0 && exp_val >= -2 && exp_val <= 2) {
    # 使用普通格式
    sprintf(paste0("%.", decimal_places, "f"), x_num)
  } else {
    # 使用科学计数法
    sprintf(paste0("%.", sig_digits-1, "e"), x_num)
  }
}

# 合并系数和显著性符号
coef_cols <- c('Coef_dist', 'Coef_ele', 'Coef_f_abund', 'Coef_g_abund', 'Coef_wsave')
sig_cols <- c('Sig_dist', 'Sig_ele', 'Sig_f_abund', 'Sig_g_abund', 'Sig_wsave')

for (i in 1:length(coef_cols)) {
  coef_col <- coef_cols[i]
  sig_col <- sig_cols[i]
  
  if (coef_col %in% names(results_summary) && sig_col %in% names(results_summary)) {
    # 创建新的合并列
    results_summary[[coef_col]] <- mapply(function(coef_val, sig_val) {
      # 首先检查coef_val是否为NA或"<NA>"
      if (is.na(coef_val) || (is.character(coef_val) && coef_val == "<NA>")) return(NA)
      
      # 格式化系数为3位有效数字
      formatted_coef <- format_significant(coef_val, 3)
      
      # 如果格式化失败，返回NA
      if (is.na(formatted_coef)) return(NA)
      
      # 添加显著性符号作为上标
      if (!is.na(sig_val) && sig_val != "" && sig_val != "NA") {
        paste0(formatted_coef, "^", sig_val)
      } else {
        formatted_coef
      }
    }, results_summary[[coef_col]], results_summary[[sig_col]], SIMPLIFY = TRUE)
  }
}

# 删除原来的显著性列（可选）
results_summary <- results_summary[, !names(results_summary) %in% sig_cols]

# 重新排列列的顺序
basic_cols <- c("City", "Radius", "Sample_Size", "Adj_R_squared")
coef_cols_new <- names(results_summary)[grepl("^Coef_", names(results_summary))]
vif_cols_new <- names(results_summary)[grepl("^VIF_", names(results_summary))]
other_cols <- setdiff(names(results_summary), c(basic_cols, coef_cols_new, vif_cols_new))

results_summary <- results_summary[, c(basic_cols, coef_cols_new, vif_cols_new, other_cols)]

# 保存结果
write.csv(results_summary, 
          "E:/论文/量化植被降温作用/画图数据/regression_results_summary_temmax_var_formatted.csv", 
          row.names = FALSE,
          quote = FALSE,
          na = "")

print("格式化后的统计结果已保存")
print(head(results_summary))

########### temmin
# 假设你的数据框名为diff_data
# 初始化存储变量
r2_list <- NULL
coef_list <- list()
rmse_list <- NULL
n_list <- NULL
p_list <- list()
vif_list <- list()
adj_r2_list <- NULL

# 初始化pred列为NA
diff_data$pred <- NA

# 获取所有城市-半径组合
city_radius_combinations <- diff_data %>% 
  dplyr::select(city, radius) %>% 
  distinct() %>%
  arrange(city, radius)

print(paste("共有", nrow(city_radius_combinations), "个城市-半径组合"))

# 遍历每个城市-半径组合
for (i in 1:nrow(city_radius_combinations)) {
  current_city <- city_radius_combinations$city[i]
  current_radius <- city_radius_combinations$radius[i]
  
  # 提取当前组合的数据
  tmp1 <- diff_data[diff_data$city == current_city & diff_data$radius == current_radius, ]
  
  # # 根据城市选择变量和清理数据
  # if (current_city == "Shanghai") {
  #   required_vars <- c("temave", "g_abund", "ele")
  #   regression_formula <- temave ~ g_abund + ele
  # } else {
  #   required_vars <- c("temave", "f_abund", "g_abund", "ele")
  #   regression_formula <- temave ~ f_abund + g_abund + ele
  # }
  
  # 根据城市选择变量和清理数据
  if (current_city == "Shanghai") {
    required_vars <- c("temmin", "g_abund", "ele","wsave","dist")#,"F_impervious")
    regression_formula <- temmin ~ g_abund + ele + wsave + dist# + F_impervious
  } else {
    required_vars <- c("temmin", "f_abund", "g_abund", "ele","wsave","dist")#,"F_impervious")
    regression_formula <- temmin ~ f_abund + g_abund + ele + wsave + dist# + F_impervious
  }
  
  # 找到完整数据的行索引
  valid_indices <- complete.cases(tmp1[, required_vars])
  tmp1_clean <- tmp1[valid_indices, ]
  
  # 检查样本量是否足够
  if (nrow(tmp1_clean) < 5) {
    print(paste("城市", current_city, "半径", current_radius, "样本量不足，跳过"))
    next
  }
  
  # 构建回归模型
  mlr_tmp <- lm(regression_formula, data = tmp1_clean)
  
  # 提取统计信息
  fit_summary <- summary(mlr_tmp)
  
  # 创建组合标识
  combination_id <- paste0(current_city, "_", current_radius, "m")
  
  # 存储统计信息
  r2_list <- append(r2_list, fit_summary$r.squared)
  adj_r2_list <- append(adj_r2_list, fit_summary$adj.r.squared)  # 新增这行
  coef_list[[combination_id]] <- mlr_tmp$coefficients
  rmse_list <- append(rmse_list, sqrt(mean(fit_summary$residuals^2)))
  n_list <- append(n_list, nrow(tmp1_clean))
  p_list[[combination_id]] <- round(fit_summary$coef[, 4], 5)
  
  # 计算VIF（如果变量数量大于1）
  if (length(mlr_tmp$coefficients) > 2) {
    vif_values <- tryCatch(car::vif(mlr_tmp), error = function(e) NA)
    vif_list[[combination_id]] <- vif_values
  }
  
  # 计算预测值
  pred_values <- predict(mlr_tmp, tmp1_clean)
  
  # 正确地将预测值赋值回原数据
  # 找到原始数据中对应当前城市和半径的行
  original_indices <- which(diff_data$city == current_city & diff_data$radius == current_radius)
  # 从这些行中找到有完整数据的行
  valid_original_indices <- original_indices[valid_indices]
  
  # 将预测值赋值到正确的位置
  diff_data[valid_original_indices, "pred"] <- pred_values
  
  print(paste("完成:", current_city, current_radius, "m, 样本数:", nrow(tmp1_clean), 
              "R²:", round(fit_summary$r.squared, 3)))
}

# 准备绘图数据（只包含有预测值的数据）
plot_data <- diff_data[!is.na(diff_data$pred), ]

# 过滤异常值
plot_data <- plot_data[plot_data$pred < 100, ]

# 基于实际绘图数据重新计算统计指标，确保标签与图形数据对应
library(dplyr)
plot_summary <- plot_data %>%
  group_by(city, radius) %>%
  dplyr::summarise(
    n = n(),
    r2 = cor(temave, pred, use = "complete.obs")^2,
    rmse = sqrt(mean((temave - pred)^2, na.rm = TRUE)),
    .groups = 'drop'
  )

# 添加调整后的R²到plot_summary
# 首先创建valid_combinations列表
valid_combinations <- names(coef_list)
plot_summary$adj_r2 <- NA

# 通过匹配combination_id来获取调整后的R²
for (i in 1:nrow(plot_summary)) {
  current_city <- plot_summary$city[i]
  current_radius <- plot_summary$radius[i]
  combination_id <- paste0(current_city, "_", current_radius, "m")
  
  # 找到对应的调整后R²值
  idx <- which(valid_combinations == combination_id)
  if (length(idx) > 0) {
    plot_summary$adj_r2[i] <- adj_r2_list[idx]
  }
}

# 创建标签，使用调整后的R²
plot_summary <- plot_summary %>%
  dplyr::mutate(
    adj_r2_label = paste0('Adj R²=', round(adj_r2, 2)),  # 使用调整后的R²
    rmse_label = paste0('RMSE=', round(rmse, 3), '°C'),
    n_label = paste0('n=', n)
  )

# 检查数据范围并设置坐标轴
data_range_x <- range(plot_data$pred, na.rm = TRUE)
data_range_y <- range(plot_data$temmin, na.rm = TRUE)
axis_min <- min(c(data_range_x, data_range_y)) - 0.5
axis_max <- max(c(data_range_x, data_range_y)) + 0.5

# 定义城市顺序
city_order <- c("Beijing",  "MCPRD","Shanghai")
diff_data$city <- factor(diff_data$city, levels = city_order)
plot_data$city <- factor(plot_data$city, levels = city_order)
plot_summary$city <- factor(plot_summary$city, levels = city_order)

# 定义半径顺序（从大到小）
radius_order <- c("5000", "2000", "1000", "500", "200", "100")
diff_data$radius <- factor(diff_data$radius, levels = radius_order, ordered = TRUE)
plot_data$radius <- factor(plot_data$radius, levels = radius_order, ordered = TRUE)
plot_summary$radius <- factor(plot_summary$radius, levels = radius_order, ordered = TRUE)

# 创建新的组合变量，用于分面
comb_levels <- c()
for (c in city_order) {
  for (r in radius_order) {
    comb_levels <- c(comb_levels, paste(c, r, "m"))
  }
}

diff_data$city_radius <- factor(paste(diff_data$city, diff_data$radius, "m"),
                                levels = comb_levels, ordered = TRUE)

# 加载必要的包
library(ggplot2)
library(ggpointdensity)

# 绘图
png(file = 'E:/论文/量化植被降温作用/画图/fig3-1-Tmin-radius.png', width = 1300, height = 1800)

p2 <- ggplot(data = plot_data, aes(x = pred, y = temmin)) + 
  geom_pointdensity(size = 2) + 
  scale_color_gradientn('Point counts', colours = rev(palette)) +
  geom_abline(intercept = 0, slope = 1) + 
  ylim(-7, 7) + 
  xlim(-7, 7) +
  xlab('SIM △Tmin (°C)') + 
  ylab('OBS △Tmin (°C)') +
  theme(
    panel.background = element_rect(fill = 'white'),
    panel.grid.major = element_blank(),
    panel.border = element_rect(fill = NA, color = "black", size = 0.8, linetype = "solid"),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = 20),
    axis.text.y = element_text(size = 20),
    axis.title.x = element_text(size = 25),
    axis.title.y = element_text(size = 25),
    legend.title = element_text(size = 25),
    legend.text = element_text(size = 20),
    legend.key.height = unit(30, 'pt'),
    legend.key.width = unit(200, 'pt'),
    legend.position = 'bottom',
    plot.title = element_text(hjust = 0.5, size = 30),
    strip.text = element_text(size = 20),
    strip.background = element_blank()
  ) +
  geom_text(data = plot_summary, 
            x = 4, y = -7 + 4.5, 
            aes(label = n_label), size = 7, hjust = 0) +
  geom_text(data = plot_summary, 
            x = 4, y = -7 + 2.5, 
            aes(label = adj_r2_label), size = 7, hjust = 0) +
  geom_text(data = plot_summary, 
            x = 2, y = -7 + 0.5, 
            aes(label = rmse_label), size = 7, hjust = 0) +
  facet_wrap(~radius~city, ncol = 3)

print(p2)
dev.off()

# 输出统计摘要
print("=== 回归分析结果摘要 ===")
for (i in 1:length(valid_combinations)) {
  combo <- valid_combinations[i]
  print(paste("组合:", combo))
  print(paste("  样本数:", n_list[i]))
  print(paste("  R²:", round(r2_list[i], 3)))
  print(paste("  调整后R²:", round(adj_r2_list[i], 3)))  # 新增这行
  print(paste("  RMSE:", round(rmse_list[i], 3)))
  print(paste("  回归系数:", paste(names(coef_list[[combo]]), "=", round(coef_list[[combo]], 5), collapse = ", ")))
  print(paste("  显著性水平:", paste(names(p_list[[combo]]), "=", p_list[[combo]], collapse = ", ")))
  if (!is.null(vif_list[[combo]]) && !all(is.na(vif_list[[combo]]))) {
    print(paste("  VIF:", paste(names(vif_list[[combo]]), "=", round(vif_list[[combo]], 2), collapse = ", ")))
  }
  print("---")
}

# Extract city and radius information for the summary
city_from_combo <- city_radius_combinations$city
radius_from_combo <- city_radius_combinations$radius

# 保存统计结果到CSV
results_summary <- data.frame(
  City = city_from_combo,
  Radius = radius_from_combo,
  Sample_Size = n_list,
  R_squared = round(r2_list, 2),
  Adj_R_squared = round(adj_r2_list, 2),  # 新增调整后的R²
  RMSE = round(rmse_list, 2)
)

# 添加回归系数、显著性和VIF列
for (combo in valid_combinations) {
  coefs <- coef_list[[combo]]
  p_vals <- p_list[[combo]]
  vif_vals <- vif_list[[combo]]
  
  # 为每个回归系数创建列
  for (coef_name in names(coefs)) {
    # 创建系数列名
    coef_col_name <- paste0("Coef_", coef_name)
    # 创建显著性列名
    p_col_name <- paste0("P_value_", coef_name)
    # 创建显著性标记列名
    sig_col_name <- paste0("Sig_", coef_name)
    
    # 如果列不存在，先创建并填充NA
    if (!coef_col_name %in% names(results_summary)) {
      results_summary[[coef_col_name]] <- NA
      results_summary[[p_col_name]] <- NA
      results_summary[[sig_col_name]] <- ""
    }
    
    # 找到当前组合在results_summary中的行
    row_idx <- which(paste0(results_summary$City, "_", results_summary$Radius, "m") == combo)
    
    # 填充系数值 - 使用sprintf确保保留8位小数
    results_summary[row_idx, coef_col_name] <- sprintf("%.8f", coefs[coef_name])
    
    # 填充p值 - 使用sprintf确保保留8位小数
    results_summary[row_idx, p_col_name] <- sprintf("%.8f", p_vals[coef_name])
    
    # 根据p值添加显著性标记（添加NA检查）
    p_val <- p_vals[coef_name]
    
    # 检查p_val是否为NA或NULL
    if (is.na(p_val) || is.null(p_val)) {
      sig_mark <- "NA"
    } else if (p_val < 0.001) {
      sig_mark <- "***"
    } else if (p_val < 0.01) {
      sig_mark <- "**"
    } else if (p_val < 0.05) {
      sig_mark <- "*"
    } else if (p_val < 0.1) {
      sig_mark <- "."
    } else {
      sig_mark <- ""
    }
    results_summary[row_idx, sig_col_name] <- sig_mark
  }
  
  # 添加VIF值（跳过截距项）
  if (!is.null(vif_vals) && !all(is.na(vif_vals))) {
    for (var_name in names(vif_vals)) {
      # 创建VIF列名
      vif_col_name <- paste0("VIF_", var_name)
      
      # 如果VIF列不存在，先创建并填充NA
      if (!vif_col_name %in% names(results_summary)) {
        results_summary[[vif_col_name]] <- NA
      }
      
      # 找到当前组合在results_summary中的行
      row_idx <- which(paste0(results_summary$City, "_", results_summary$Radius, "m") == combo)
      
      # 填充VIF值 - 使用sprintf确保保留8位小数
      results_summary[row_idx, vif_col_name] <- sprintf("%.8f", vif_vals[var_name])
    }
  }
}

# 同时修改基本统计信息的格式，确保一致性
results_summary$R_squared <- sprintf("%.8f", as.numeric(results_summary$R_squared))
results_summary$Adj_R_squared <- sprintf("%.8f", as.numeric(results_summary$Adj_R_squared))
results_summary$RMSE <- sprintf("%.8f", as.numeric(results_summary$RMSE))

# 重新排列列的顺序，让基本信息在前面
basic_cols <- c("City", "Radius", "Sample_Size", "R_squared", "Adj_R_squared", "RMSE")
coef_cols <- names(results_summary)[grepl("^Coef_", names(results_summary))]
p_cols <- names(results_summary)[grepl("^P_value_", names(results_summary))]
sig_cols <- names(results_summary)[grepl("^Sig_", names(results_summary))]
vif_cols <- names(results_summary)[grepl("^VIF_", names(results_summary))]

# 按变量名排序各类列
coef_cols <- coef_cols[order(gsub("Coef_", "", coef_cols))]
p_cols <- p_cols[order(gsub("P_value_", "", p_cols))]
sig_cols <- sig_cols[order(gsub("Sig_", "", sig_cols))]
vif_cols <- vif_cols[order(gsub("VIF_", "", vif_cols))]

results_summary <- results_summary[, c(basic_cols, coef_cols, p_cols, sig_cols, vif_cols)]
results_summary <- results_summary[, c('City','Radius','Sample_Size','Adj_R_squared','Coef_dist',
                                       'Coef_ele','Coef_f_abund','Coef_g_abund','Coef_wsave',
                                       'Sig_dist','Sig_ele','Sig_f_abund','Sig_g_abund','Sig_wsave',
                                       'VIF_dist','VIF_ele','VIF_f_abund','VIF_g_abund','VIF_wsave')]
# 使用write.csv时设置更多参数确保数值格式
write.csv(results_summary, 
          "E:/论文/量化植被降温作用/画图数据/regression_results_summary_temmin_var.csv", 
          row.names = FALSE,
          quote = FALSE,  # 不给数值加引号
          na = "")        # NA值显示为空

print("统计结果已保存到 E:/论文/量化植被降温作用/画图数据/regression_results_summary_temmin_var.csv")

# 格式化 Adj_R_squared 为两位小数
results_summary$Adj_R_squared <- sprintf("%.2f", as.numeric(results_summary$Adj_R_squared))

# 格式化 VIF 列为两位小数
vif_cols <- c('VIF_dist', 'VIF_ele', 'VIF_f_abund', 'VIF_g_abund', 'VIF_wsave')
for (col in vif_cols) {
  if (col %in% names(results_summary)) {
    results_summary[[col]] <- ifelse(is.na(results_summary[[col]]) | results_summary[[col]] == "<NA>", 
                                     NA, 
                                     sprintf("%.2f", as.numeric(results_summary[[col]])))
  }
}

# 修正后的函数：将数值转换为3位有效数字的格式
format_significant <- function(x, sig_digits = 3) {
  # 首先检查是否为NA或字符"<NA>"
  if (is.na(x) || (is.character(x) && x == "<NA>")) return(NA)
  
  # 尝试转换为数值
  x_num <- suppressWarnings(as.numeric(x))
  
  # 如果转换失败，返回NA
  if (is.na(x_num)) return(NA)
  
  # 如果是0，返回特定格式
  if (x_num == 0) return("0.00")
  
  # 计算需要的小数位数
  exp_val <- floor(log10(abs(x_num)))
  decimal_places <- sig_digits - 1 - exp_val
  
  if (decimal_places >= 0 && exp_val >= -2 && exp_val <= 2) {
    # 使用普通格式
    sprintf(paste0("%.", decimal_places, "f"), x_num)
  } else {
    # 使用科学计数法
    sprintf(paste0("%.", sig_digits-1, "e"), x_num)
  }
}

# 合并系数和显著性符号
coef_cols <- c('Coef_dist', 'Coef_ele', 'Coef_f_abund', 'Coef_g_abund', 'Coef_wsave')
sig_cols <- c('Sig_dist', 'Sig_ele', 'Sig_f_abund', 'Sig_g_abund', 'Sig_wsave')

for (i in 1:length(coef_cols)) {
  coef_col <- coef_cols[i]
  sig_col <- sig_cols[i]
  
  if (coef_col %in% names(results_summary) && sig_col %in% names(results_summary)) {
    # 创建新的合并列
    results_summary[[coef_col]] <- mapply(function(coef_val, sig_val) {
      # 首先检查coef_val是否为NA或"<NA>"
      if (is.na(coef_val) || (is.character(coef_val) && coef_val == "<NA>")) return(NA)
      
      # 格式化系数为3位有效数字
      formatted_coef <- format_significant(coef_val, 3)
      
      # 如果格式化失败，返回NA
      if (is.na(formatted_coef)) return(NA)
      
      # 添加显著性符号作为上标
      if (!is.na(sig_val) && sig_val != "" && sig_val != "NA") {
        paste0(formatted_coef, "^", sig_val)
      } else {
        formatted_coef
      }
    }, results_summary[[coef_col]], results_summary[[sig_col]], SIMPLIFY = TRUE)
  }
}

# 删除原来的显著性列（可选）
results_summary <- results_summary[, !names(results_summary) %in% sig_cols]

# 重新排列列的顺序
basic_cols <- c("City", "Radius", "Sample_Size", "Adj_R_squared")
coef_cols_new <- names(results_summary)[grepl("^Coef_", names(results_summary))]
vif_cols_new <- names(results_summary)[grepl("^VIF_", names(results_summary))]
other_cols <- setdiff(names(results_summary), c(basic_cols, coef_cols_new, vif_cols_new))

results_summary <- results_summary[, c(basic_cols, coef_cols_new, vif_cols_new, other_cols)]

# 保存结果
write.csv(results_summary, 
          "E:/论文/量化植被降温作用/画图数据/regression_results_summary_temmin_var_formatted.csv", 
          row.names = FALSE,
          quote = FALSE,
          na = "")

print("格式化后的统计结果已保存")
print(head(results_summary))

########### temave~dist+wsave+F_imp
# 假设你的数据框名为diff_data
# 初始化存储变量
# 初始化存储变量
library(relaimpo)

r2_list <- NULL
adj_r2_list <- NULL  # 新增：存储调整后的R²
coef_list <- list()
rmse_list <- NULL
n_list <- NULL
p_list <- list()
vif_list <- list()
var_importance_list <- list()   # 新增：存储方差分解结果

# 初始化pred列为NA
diff_data$pred <- NA

diff_5000 <- diff_data[diff_data$radius == '5000',]

# 获取所有城市-半径组合
city_radius_combinations <- diff_5000 %>% 
  dplyr::select(city, radius) %>% 
  distinct() %>%
  arrange(city, radius)

print(paste("共有", nrow(city_radius_combinations), "个城市-半径组合"))

# 遍历每个城市-半径组合
for (i in 1:nrow(city_radius_combinations)) {
  current_city <- city_radius_combinations$city[i]
  current_radius <- city_radius_combinations$radius[i]
  
  # 提取当前组合的数据
  tmp1 <- diff_5000[diff_5000$city == current_city & diff_5000$radius == current_radius, ]
  
  # 根据城市选择变量和清理数据
  if (current_city == "Shanghai") {
    required_vars <- c("temave", "g_abund", "ele","wsave","dist")#,"F_impervious")
    regression_formula <- temave ~ g_abund + ele + wsave + dist# + F_impervious
  } else {
    required_vars <- c("temave", "f_abund", "g_abund", "ele","wsave","dist")#,"F_impervious")
    regression_formula <- temave ~ f_abund + g_abund + ele + wsave + dist# + F_impervious
  }
  
  # 找到完整数据的行索引
  valid_indices <- complete.cases(tmp1[, required_vars])
  tmp1_clean <- tmp1[valid_indices, ]
  
  # 检查样本量是否足够
  if (nrow(tmp1_clean) < 5) {
    print(paste("城市", current_city, "半径", current_radius, "样本量不足，跳过"))
    next
  }
  
  # 构建回归模型
  mlr_tmp <- lm(regression_formula, data = tmp1_clean)
  
  # 提取统计信息
  fit_summary <- summary(mlr_tmp)
  
  # 创建组合标识
  combination_id <- paste0(current_city, "_", current_radius, "m")
  
  # 存储统计信息
  r2_list <- append(r2_list, fit_summary$r.squared)
  adj_r2_list <- append(adj_r2_list, fit_summary$adj.r.squared)  # 新增这行
  coef_list[[combination_id]] <- mlr_tmp$coefficients
  rmse_list <- append(rmse_list, sqrt(mean(fit_summary$residuals^2)))
  n_list <- append(n_list, nrow(tmp1_clean))
  p_list[[combination_id]] <- round(fit_summary$coef[, 4], 5)
  
  # 计算VIF（如果变量数量大于1）
  if (length(mlr_tmp$coefficients) > 2) {
    vif_values <- tryCatch(car::vif(mlr_tmp), error = function(e) NA)
    vif_list[[combination_id]] <- vif_values
  }
  
  # ==== 新增：方差分解 ====
  relimp <- calc.relimp(mlr_tmp, type = "lmg", rela = TRUE)  # rela=TRUE表示百分比
  var_importance_list[[combination_id]] <- relimp$lmg   # 保存每个变量的贡献比例
  
  # 计算预测值
  pred_values <- predict(mlr_tmp, tmp1_clean)
  
  # 正确地将预测值赋值回原数据
  # 找到原始数据中对应当前城市和半径的行
  original_indices <- which(diff_5000$city == current_city & diff_5000$radius == current_radius)
  # 从这些行中找到有完整数据的行
  valid_original_indices <- original_indices[valid_indices]
  
  # 将预测值赋值到正确的位置
  diff_5000[valid_original_indices, "pred"] <- pred_values
  
  print(paste("完成:", current_city, current_radius, "m, 样本数:", nrow(tmp1_clean), 
              "R²:", round(fit_summary$r.squared, 3),
              "| 方差分解:", paste(names(relimp$lmg), round(relimp$lmg*100, 1), "%", collapse="; ")))
  
}

# 准备绘图数据（只包含有预测值的数据）
plot_data <- diff_5000[!is.na(diff_5000$pred), ]

# 过滤异常值
plot_data <- plot_data[plot_data$pred < 100, ]

# 基于实际绘图数据重新计算统计指标，确保标签与图形数据对应
library(dplyr)
plot_summary <- plot_data %>%
  group_by(city, radius) %>%
  dplyr::summarise(
    n = n(),
    r2 = cor(temave, pred, use = "complete.obs")^2,
    rmse = sqrt(mean((temave - pred)^2, na.rm = TRUE)),
    .groups = 'drop'
  )

# 添加调整后的R²到plot_summary
# 首先创建valid_combinations列表
valid_combinations <- names(coef_list)
plot_summary$adj_r2 <- NA

# 通过匹配combination_id来获取调整后的R²
for (i in 1:nrow(plot_summary)) {
  current_city <- plot_summary$city[i]
  current_radius <- plot_summary$radius[i]
  combination_id <- paste0(current_city, "_", current_radius, "m")
  
  # 找到对应的调整后R²值
  idx <- which(valid_combinations == combination_id)
  if (length(idx) > 0) {
    plot_summary$adj_r2[i] <- adj_r2_list[idx]
  }
}

# 创建标签，使用调整后的R²
plot_summary <- plot_summary %>%
  dplyr::mutate(
    adj_r2_label = paste0('Adj R²=', round(adj_r2, 2)),  # 使用调整后的R²
    rmse_label = paste0('RMSE=', round(rmse, 3), '°C'),
    n_label = paste0('n=', n)
  )

# 检查数据范围并设置坐标轴
data_range_x <- range(plot_data$pred, na.rm = TRUE)
data_range_y <- range(plot_data$temave, na.rm = TRUE)
axis_min <- min(c(data_range_x, data_range_y)) - 0.5
axis_max <- max(c(data_range_x, data_range_y)) + 0.5

# 定义城市顺序
city_order <- c("Beijing",  "MCPRD","Shanghai")
diff_5000$city <- factor(diff_5000$city, levels = city_order)
plot_data$city <- factor(plot_data$city, levels = city_order)
plot_summary$city <- factor(plot_summary$city, levels = city_order)

# 定义半径顺序（从大到小）
radius_order <- c("5000", "2000", "1000", "500", "200", "100")
diff_5000$radius <- factor(diff_5000$radius, levels = radius_order, ordered = TRUE)
plot_data$radius <- factor(plot_data$radius, levels = radius_order, ordered = TRUE)
plot_summary$radius <- factor(plot_summary$radius, levels = radius_order, ordered = TRUE)

# 创建新的组合变量，用于分面
comb_levels <- c()
for (c in city_order) {
  for (r in radius_order) {
    comb_levels <- c(comb_levels, paste(c, r, "m"))
  }
}

diff_5000$city_radius <- factor(paste(diff_5000$city, diff_5000$radius, "m"),
                                levels = comb_levels, ordered = TRUE)

# 加载必要的包
library(ggplot2)
library(ggpointdensity)

# 绘图
png(file = 'E:/论文/量化植被降温作用/画图/fig3-1-Tave+var-F_impervious-radius.png', width = 1300, height = 1800)

p2 <- ggplot(data = plot_data, aes(x = pred, y = temave)) + 
  geom_pointdensity(size = 2) + 
  scale_color_gradientn('Point counts', colours = rev(palette)) +
  geom_abline(intercept = 0, slope = 1) + 
  ylim(-7, 7) + 
  xlim(-7, 7) +
  xlab('SIM △T (°C)') + 
  ylab('OBS △T (°C)') +
  theme(
    panel.background = element_rect(fill = 'white'),
    panel.grid.major = element_blank(),
    panel.border = element_rect(fill = NA, color = "black", size = 0.8, linetype = "solid"),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = 20),
    axis.text.y = element_text(size = 20),
    axis.title.x = element_text(size = 25),
    axis.title.y = element_text(size = 25),
    legend.title = element_text(size = 25),
    legend.text = element_text(size = 20),
    legend.key.height = unit(30, 'pt'),
    legend.key.width = unit(200, 'pt'),
    legend.position = 'bottom',
    plot.title = element_text(hjust = 0.5, size = 30),
    strip.text = element_text(size = 20),
    strip.background = element_blank()
  ) +
  geom_text(data = plot_summary, 
            x = 4, y = -7 + 4.5, 
            aes(label = n_label), size = 7, hjust = 0) +
  geom_text(data = plot_summary, 
            x = 4, y = -7 + 2.5, 
            aes(label = adj_r2_label), size = 7, hjust = 0) +
  geom_text(data = plot_summary, 
            x = 2, y = -7 + 0.5, 
            aes(label = rmse_label), size = 7, hjust = 0) +
  facet_wrap(~city, ncol = 3)

print(p2)
dev.off()

# 输出统计摘要
print("=== 回归分析结果摘要 ===")
for (i in 1:nrow(city_radius_combinations)) {
  current_city <- city_radius_combinations$city[i]
  current_radius <- city_radius_combinations$radius[i]
  combination_id <- paste0(current_city, "_", current_radius, "m")
  
  print(paste("组合:", current_city, current_radius, "m"))
  print(paste("  样本数:", n_list[i]))
  print(paste("  R²:", round(r2_list[i], 3)))
  print(paste("  调整后R²:", round(adj_r2_list[i], 3)))  # 新增这行
  print(paste("  RMSE:", round(rmse_list[i], 3)))
  
  # 检查系数是否存在
  if (!is.null(coef_list[[combination_id]])) {
    coef_names <- names(coef_list[[combination_id]])
    coef_values <- coef_list[[combination_id]]
    print(paste("  回归系数:", paste(coef_names, "=", coef_values, collapse = ", ")))
  }
  
  # 检查显著性水平是否存在
  if (!is.null(p_list[[combination_id]])) {
    p_names <- names(p_list[[combination_id]])
    p_values <- p_list[[combination_id]]
    print(paste("  显著性水平:", paste(p_names, "=", p_values, collapse = ", ")))
  }
  
  # 检查VIF是否存在
  if (!is.null(vif_list[[combination_id]]) && !all(is.na(vif_list[[combination_id]]))) {
    vif_names <- names(vif_list[[combination_id]])
    vif_values <- round(vif_list[[combination_id]], 2)
    print(paste("  VIF:", paste(vif_names, "=", vif_values, collapse = ", ")))
  }
  print("---")
}

# Extract city and radius information for the summary
city_from_combo <- city_radius_combinations$city
radius_from_combo <- city_radius_combinations$radius

# 保存统计结果到CSV
results_summary <- data.frame(
  City = city_from_combo,
  Radius = radius_from_combo,
  Sample_Size = n_list,
  R_squared = round(r2_list, 3),
  Adj_R_squared = round(adj_r2_list, 3),  # 新增调整后的R²
  RMSE = round(rmse_list, 3)
)

# 添加回归系数、显著性和VIF列
for (combo in valid_combinations) {
  coefs <- coef_list[[combo]]
  p_vals <- p_list[[combo]]
  vif_vals <- vif_list[[combo]]
  
  # 为每个回归系数创建列
  for (coef_name in names(coefs)) {
    # 创建系数列名
    coef_col_name <- paste0("Coef_", coef_name)
    # 创建显著性列名
    p_col_name <- paste0("P_value_", coef_name)
    # 创建显著性标记列名
    sig_col_name <- paste0("Sig_", coef_name)
    
    # 如果列不存在，先创建并填充NA
    if (!coef_col_name %in% names(results_summary)) {
      results_summary[[coef_col_name]] <- NA
      results_summary[[p_col_name]] <- NA
      results_summary[[sig_col_name]] <- ""
    }
    
    # 找到当前组合在results_summary中的行
    row_idx <- which(paste0(results_summary$City, "_", results_summary$Radius, "m") == combo)
    
    # 填充系数值
    results_summary[row_idx, coef_col_name] <- round(coefs[coef_name], 5)
    
    # 填充p值
    results_summary[row_idx, p_col_name] <- p_vals[coef_name]
    
    # 根据p值添加显著性标记（添加NA检查）
    p_val <- p_vals[coef_name]
    
    # 检查p_val是否为NA或NULL
    if (is.na(p_val) || is.null(p_val)) {
      sig_mark <- "NA"
    } else if (p_val < 0.001) {
      sig_mark <- "***"
    } else if (p_val < 0.01) {
      sig_mark <- "**"
    } else if (p_val < 0.05) {
      sig_mark <- "*"
    } else if (p_val < 0.1) {
      sig_mark <- "."
    } else {
      sig_mark <- ""
    }
    results_summary[row_idx, sig_col_name] <- sig_mark
  }
  
  # 添加VIF值（跳过截距项）
  if (!is.null(vif_vals) && !all(is.na(vif_vals))) {
    for (var_name in names(vif_vals)) {
      # 创建VIF列名
      vif_col_name <- paste0("VIF_", var_name)
      
      # 如果VIF列不存在，先创建并填充NA
      if (!vif_col_name %in% names(results_summary)) {
        results_summary[[vif_col_name]] <- NA
      }
      
      # 找到当前组合在results_summary中的行
      row_idx <- which(paste0(results_summary$City, "_", results_summary$Radius, "m") == combo)
      
      # 填充VIF值
      results_summary[row_idx, vif_col_name] <- round(vif_vals[var_name], 3)
    }
  }
}

# 重新排列列的顺序，让基本信息在前面
basic_cols <- c("City", "Radius", "Sample_Size", "R_squared", "Adj_R_squared", "RMSE")
coef_cols <- names(results_summary)[grepl("^Coef_", names(results_summary))]
p_cols <- names(results_summary)[grepl("^P_value_", names(results_summary))]
sig_cols <- names(results_summary)[grepl("^Sig_", names(results_summary))]
vif_cols <- names(results_summary)[grepl("^VIF_", names(results_summary))]

# 按变量名排序各类列
coef_cols <- coef_cols[order(gsub("Coef_", "", coef_cols))]
p_cols <- p_cols[order(gsub("P_value_", "", p_cols))]
sig_cols <- sig_cols[order(gsub("Sig_", "", sig_cols))]
vif_cols <- vif_cols[order(gsub("VIF_", "", vif_cols))]

results_summary <- results_summary[, c(basic_cols, coef_cols, p_cols, sig_cols, vif_cols)]                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  

write.csv(results_summary, "E:/论文/量化植被降温作用/画图数据/regression_results_summary_temave+dist+wsave.csv", row.names = FALSE)
print("统计结果已保存到 E:/论文/量化植被降温作用/画图数据/regression_results_summary_temave+dist+wsave_F_imp.csv")
