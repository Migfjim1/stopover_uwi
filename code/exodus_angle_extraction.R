library(data.table)
library(mgcv)
library(dplyr)
library(ggplot2)

#this figures out the number of files used to create the stopover maps
files=list.files("./data/exodus_sweeps_used_for_stopover", pattern=".csv", full.names = T)
file_count=data.frame()
for(s in files){
    print(s)
    year_data=fread(s)
    year_data=year_data[,1:9]
    file_count=rbind(year_data, file_count)
}
length(unique(substr(file_count$Key,12,15)))
file_count$radar_id=substr(file_count$Key,12,15)
file_count$year=substr(file_count$Key,21,24)
file_count=subset(file_count, radar_id!="KEWX")
file_count$year=as.numeric(file_count$year)
file_count=subset(file_count, year>2015 & year<2021)

#this figures out the number of files used to calculate exodus curves 
files=list.files("./data/exodus_sweeps", pattern=".csv", full.names = T)
file_count=data.frame()
for(s in files){
  print(s)
    year_data=fread(s)
    year_data=year_data[,1:9]
    file_count=rbind(year_data, file_count)
  }
file_count$site=substr(file_count$filename,1,4)
file_count=subset(file_count, site!="cann" & site!="down" & site!="repl" & site!=" val" & site!=" nam"
         & site!="obje" & site!="KEWX" )
length(unique(substr(file_count$filename,1,4)))


files=list.files("./data/exodus_sweeps", pattern=".csv", full.names = F)
radar_names=unique(substr(files, 15,18))

all_angles=data.frame()
for(s in radar_names){
  print(s)
  files_to_read=list.files("./data/exodus_sweeps", pattern=s,full.names = T)
  
  radar_data=data.frame()
  for(r in files_to_read){
    year_data=read.csv(r)
    year_data=year_data[,1:9]
    radar_data=rbind(year_data, radar_data)
  }
  radar_data$radar_id=substr(radar_data$filename,1,4)
  radar_data$remove_errors=ifelse(radar_data$radar_id==radar_data$radar_id[1], 1, NA)

  
  radar_data$samplingperiod=as.Date(substr(radar_data$filename, 5,12), format = "%Y%m%d")
  radar_data$filename=as.character(radar_data$filename)
  radar_data$mean_eta=as.numeric(as.character(radar_data$mean_eta))
  radar_data$median_eta=as.numeric(as.character(radar_data$median_eta))
  radar_data$max_pixels=as.numeric(as.character(radar_data$max_pixels))
  radar_data$pixels_not_rain=as.numeric(as.character(radar_data$pixels_not_rain))
  radar_data$sunset=as.character(radar_data$sunset)
  radar_data$sunrise=as.character(radar_data$sunrise)
  radar_data$hour_after_sunset=as.numeric(as.character(radar_data$hour_after_sunset))
  radar_data$angle=as.numeric(as.character(radar_data$angle))
  
  radar_data$samplingperiod=if_else(substr(radar_data$filename, 14,15)>=0 & substr(radar_data$filename, 14,15)<=15, radar_data$samplingperiod-1, radar_data$samplingperiod)
  radar_data$filename=as.POSIXct(substr(radar_data$filename, 5,19),format='%Y%m%d_%H%M%S', tz = "UTC")
  
  radar_data$max_pixels=as.numeric(as.character(radar_data$max_pixels))
  radar_data$pixels_not_rain=as.numeric(as.character(radar_data$pixels_not_rain))
  radar_data$mean_eta=as.numeric(as.character(radar_data$mean_eta))
  radar_data$median_eta=as.numeric(as.character(radar_data$median_eta))
  radar_data$angle=as.numeric(as.character(radar_data$angle))
  
  radar_data$percent_bio=(radar_data$pixels_not_rain/radar_data$max_pixels)*100
  #hist(radar_data$percent_bio)
  
  radar_data=na.omit(radar_data)

  weather_filter=radar_data %>%
    group_by(samplingperiod)%>%
    summarise(nsamples=n(),
              min_percent_bio=min(percent_bio),
              max_eta=max(median_eta),
              mean_percent_bio=mean(percent_bio),
              mean_eta_night=mean(mean_eta))%>%
    filter(nsamples>10,
           min_percent_bio>55,
           mean_percent_bio>55, 
           mean_eta_night<quantile(mean_eta_night, .95), 
           mean_eta_night>quantile(mean_eta_night, .60))
  #hist(weather_filter$mean_percent_bio)
  radar_data=merge(weather_filter,radar_data, by= "samplingperiod")
  radar_data$samplingperiod= as.factor(radar_data$samplingperiod)
  radar_data$angle=abs(radar_data$angle)
  length(unique(radar_data$samplingperiod))
  
  # gam model using angle 
  #mod_gam4 <- gam(median_eta ~ s(angle) + s(samplingperiod, bs="re"), data=radar_data)
  #summary(mod_gam4)$r.sq
  #plot(mod_gam4)
  #prediction data
  #pdat<-expand.grid(angle=seq(0, 30, length = 400), samplingperiod = "2016-08-19")
  #pdat$xp<-predict(mod_gam4, newdata=pdat, exclude = "s(samplingperiod)")

  #plot(pdat$angle, pdat$magnitude_offset)
 
  # range01 <- function(x){(x-min(x, na.rm = T))/(max(x,na.rm = T)-min(x, na.rm = T))}
  # pdat$xp_scale=range01(pdat$xp)
  # pdat$offset_scale=range01(pdat$magnitude_offset + abs(min(pdat$magnitude_offset, na.rm=T)))
  # pdat$offset_scale_cum=cumsum(pdat$magnitude_offset + abs(min(pdat$magnitude_offset, na.rm=T)))
  # pdat$offset_scale_cum=range01(pdat$offset_scale_cum)
  # angle_25_quantile=pdat$angle[which.min(abs(pdat$offset_scale_cum-.25))]
  #plot(mod_gam4)
  
  # q25_time=which.min(abs(quantile(pdat$xp, .20)-pdat$xp[1:which.max(pdat$xp)]))
  # q25_of_max=pdat$angle[q25_time]
  # 

  # gam model using time 
  mod_gam_time <- gam(median_eta ~ s(hour_after_sunset, k=10) + s(samplingperiod, bs="re"), data=radar_data)

  #prediction data
  pred_time<-expand.grid(hour_after_sunset=seq(0, 2.5, length = 400), samplingperiod = "2016-08-19")
  pred_time$xp<-predict(mod_gam_time, newdata=pred_time, exclude = "s(samplingperiod)")
  
  
  onset_index=which.min(abs((min(pred_time$xp)+ ((max(pred_time$xp) - min(pred_time$xp)) *.15)) - pred_time$xp))
  onset__plus_15=pred_time$hour_after_sunset[onset_index]+ .25
  
  
  pred_time$xp_offset[1:400]=pred_time$xp[2:401]
  pred_time$magnitude_offset=pred_time$xp_offset- pred_time$xp
  best_time=pred_time$hour_after_sunset[which.max(pred_time$magnitude_offset)]
  
  all_angles=rbind(cbind(radar_id=radar_data$radar_id[1], best_time=best_time, onset__plus_15, r.sq=summary(mod_gam_time)$r.sq), all_angles)
  
  exodus_plot=ggplot()+
    theme_classic()+
    geom_vline(xintercept = best_time, linetype="dashed", lwd=1)+
    geom_vline(xintercept = onset__plus_15, linetype="dashed", lwd=1, color="blue")+
    # geom_vline(xintercept = 5.5, color="red")+
    # geom_vline(xintercept = 6, color="blue")+
    # geom_vline(xintercept = 6.5, color="green")+
    # geom_vline(xintercept = 7, color="black")+
    # geom_vline(xintercept = 7.5, color="yellow")+
    # geom_vline(xintercept = 8.0, color="purple")+
    # geom_vline(xintercept = 8.5, color="orange")+
    labs(x="Time after sunset (Hours)", y="Median eta across PPI")+
    ggtitle(paste(s, "r2=", round(summary(mod_gam_time)$r.sq,3), length(unique(radar_data$samplingperiod)),  sep="    "))+
    geom_line(data=pred_time, aes(x=hour_after_sunset, y=xp))
  
  
  png(paste("./plots/exodus_plots/", s, ".png", sep=""), res=300, width = 5, height = 5, units = "in",)
  print(exodus_plot)
  dev.off()
  
}

write.csv(all_angles, "./data/exodus_times.csv", row.names = F)




