gam_df<-readRDS("/Volumes/malort1/stopover_uwi/data/nexrad/KLOT/stopover/gam_inputs/gam_inputs_spring.rds")
curves<-read.csv("/Users/mjimenez/Desktop/samplingperiod_curve_cat.csv")

curves$samplingperiod<-as.factor(curves$samplingperiod)

joined <- left_join(gam_df, curves, by="samplingperiod")

joined <- joined[!is.na(joined$curve_cat), ]

saveRDS(joined, "/Users/mjimenez/Desktop/samplingperiod_curve_cat.rds")

joined$curve_cat<-as.factor(joined$curve_cat)
str(joined)
model <- lm(mean_eta ~ curve_cat, data=joined)
summary(model)

ggplot(joined, aes(x = curve_cat, y = mean_eta)) +
  geom_boxplot(outlier.alpha = 0.3) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  theme_minimal()
