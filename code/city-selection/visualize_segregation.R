library(sf)
library(dplyr)
library(ggplot2)
library(stringr)
library(tidyr)
library(bbplot)

# the who's

race <- read.csv(
  "./data/segregation_metrics/who-race.csv"
)

# maybe don't group this? I think it'd be more helpful
#  to see the average?
ggplot(race, aes(x = variable, y = ls, group = City, color = City)) +
  geom_line(linewidth = 1) +  # Line plot
  geom_point(size = 3) +  # Points on the line
  theme_minimal() +
  labs(x = "Variable", y = "LS", color = "City") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

edu <- read.csv(
  "./data/segregation_metrics/who-education.csv"
)
edu$variable <- factor(
  edu$variable,
  levels = c(
    "no hs diploma", "hs diploma", "college graduate",
    "advanced college degree")
)

ggplot(edu, aes(x = variable, y = ls, group = City, color = City)) +
  geom_line(linewidth = 1) +  # Line plot
  geom_point(size = 3) +  # Points on the line
  theme_minimal() +
  labs(x = "Variable", y = "LS", color = "City") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

inc <- read.csv(
  "./data/segregation_metrics/who-income.csv"
)
inc$variable <- factor(
  inc$variable,
  levels = unique(inc$variable)
)
ggplot(inc, aes(x = variable, y = ls, group = City, color = City)) +
  geom_line(linewidth = 1) +  # Line plot
  geom_point(size = 3) +  # Points on the line
  theme_minimal() +
  labs(x = "Variable", y = "LS", color = "City") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# City specific variation ####
race <- read.csv("./data/segregation_metrics/local-race.csv")

race$GEOID <- stringr::str_pad(
  as.character(race$GEOID),11,pad = "0"
)

tracts <- readRDS("./data/census_data/tracts.RDS")

race_dat <- readRDS(
  "./data/census_data/race/race_2020.RDS"
)

race_dat <- dplyr::bind_rows(race_dat)
race_dat <- data.frame(race_dat)

race_dat <- race_dat[,c("GEOID", "variable", "estimate", "summary_est")]
race_dat$estimate <- race_dat$estimate / race_dat$summary_est
race_wide <- race_dat %>%
  tidyr::pivot_wider(
    names_from = variable,
    values_from = estimate
  )

tracts <- dplyr::inner_join(
  tracts,
  race,
  by = c("GEOID", "City")
)
tracts <- dplyr::inner_join(
  tracts,
  race_wide,
  by = c("GEOID")
)



race_summary <- tracts %>%
  data.frame() %>% 
  rowwise() %>%
  mutate(
    unevenness = max(c_across(c(White, Black, Asian, Latino)), na.rm = TRUE),
    n_0 = sum(c_across(c(White, Black, Asian, Latino)) > 0, na.rm = TRUE),
    max_group = c("White", "Black", "Asian", "Latino")[which.max(c_across(c(White, Black, Asian, Latino)))]
  ) %>%
  ungroup()


race_summary$bin <- cut(
  race_summary$ls,
  breaks  = c(0,0.5,1,1.5,2.5)
)

to_plot <- race_summary %>% 
  data.frame %>% 
  dplyr::group_by(bin) %>% 
  dplyr::summarise(
    uneven_mu = mean(unevenness),
    uneven_sd = sd(unevenness),
    n0_mu = mean(n_0),
    n0_sd = sd(n_0),
    prop_white = mean(max_group == "White"),
    prop_black= mean(max_group == "Black"),
    prop_asian = mean(max_group == "Asian"),
    prop_latino = mean(max_group == "Latino"),
  )



windows(8,8)
tiff(
  "./plots/visualize_segregation.tiff",
  height = 8,
  width = 8,
  units = "in",
  res = 600,
  compression = "lzw"
)
{
## layout ####
m <- matrix(
  1:4,
  2,2
)
my_pal <- c(
  "#e2856e","#3772ff","#03b5aa","#190933","#3C1642"
)
layout(m)
par(mar = c(8,7,0.5,0.5), lend = 2)
## largest race/ethnicity group proportion ####
{
bbplot::blank(xlim = c(0.5,4.5), ylim = c(0,1), xaxs = "i", bty = "l")
bbplot::axis_blank(1, minor = FALSE)
bbplot::axis_blank(2)
bbplot::axis_text(
  side = 1,
  text = levels(to_plot$bin),
  at = 1:4,
  line = 0.75,
  cex = 1
)
bbplot::axis_text(
  "Segregation score",
  side = 1,
  line = 2.65,
  cex = 1.5
)
bbplot::axis_text(
  side = 2, line = 0.55, las = 1
)
bbplot::axis_text(
  "Largest race/ethnicity\ngroup proportion",
  side = 2,
  line = 2.75,
  cex = 1.5
)
for(i in 1:nrow(to_plot)){
  tmp <-c(
    to_plot$uneven_mu[i] +
    to_plot$uneven_sd[i],
    to_plot$uneven_mu[i] -
    to_plot$uneven_sd[i]
  )
  if(any(tmp>1)){
    tmp[tmp>1] <- 1
  }
  if(any(tmp<0)){
  tmp[tmp<0] <- 0
  }
    
  lines(
    x = rep(i,2),
    y = tmp,
    col = my_pal[5],
    lwd = 5
    )

}
points(
  x = 1:4,
  y = to_plot$uneven_mu,
  pch = 19,
  col = "white",
  cex = 2.5
)
points(
  x = 1:4,
  y = to_plot$uneven_mu,
  pch = 19,
  col = my_pal[5],
  cex = 1.7
)

}
## Average number of race/ethnicity groups ####
{
  bbplot::blank(xlim = c(0.5,4.5), ylim = c(0,4), xaxs = "i", bty = "l")
  bbplot::axis_blank(1, minor = FALSE)
  bbplot::axis_blank(2)
  bbplot::axis_text(
    side = 1,
    text = levels(to_plot$bin),
    at = 1:4,
    line = 0.75,
    cex = 1
  )
  bbplot::axis_text(
    "Segregation score",
    side = 1,
    line = 2.65,
    cex = 1.5
  )
  bbplot::axis_text(
    side = 2, line = 0.55, las = 1
  )
  bbplot::axis_text(
    "Average number of\nrace/ethnicity groups",
    side = 2,
    line = 2.75,
    cex = 1.5
  )
  for(i in 1:nrow(to_plot)){
      tmp <-c(
      to_plot$n0_mu[i] +
        to_plot$n0_sd[i],
      to_plot$n0_mu[i] -
        to_plot$n0_sd[i]
    )
    if(any(tmp>4)){
      tmp[tmp>4] <- 4
    }
    if(any(tmp<1)){
      tmp[tmp<1] <- 1
    }
    
    lines(
      x = rep(i,2),
      y = tmp,
      col = my_pal[5],
      lwd = 5
    )
    
  }
  points(
    x = 1:4,
    y = to_plot$n0_mu,
    pch = 19,
    col = "white",
    cex = 2.5
  )
  points(
    x = 1:4,
    y = to_plot$n0_mu,
    pch = 19,
    col = my_pal[5],
    cex = 1.7
  )
  
}


## prop by race ####
{
  my_jitter <- rep(0,4)
  #my_jitter <- seq(-0.2,0.2, length.out = 4)
  bbplot::blank(xlim = c(0.5,4.5), ylim = c(0,1), xaxs = "i", bty = "l")
  bbplot::axis_blank(1, minor = FALSE)
  bbplot::axis_blank(2)
  bbplot::axis_text(
    side = 1,
    text = levels(to_plot$bin),
    at = 1:4,
    line = 0.75,
    cex = 1
  )
  bbplot::axis_text(
    "Segregation score",
    side = 1,
    line = 2.65,
    cex = 1.5
  )
  bbplot::axis_text(
    side = 2, line = 0.55, las = 1
  )
  bbplot::axis_text(
    "Average proportion of\nrace/ethnicity group",
    side = 2,
    line = 2.75,
    cex = 1.5
  )
  ### white plot ####
  lines(
    x = c(
      1:4
    ) + my_jitter[1],
    y = to_plot$prop_white,
    col = scales::alpha(my_pal[1],0.5),
    lwd = 2
  )
  
  points(
    x = c(
      1:4
    ) + my_jitter[1],
    y = to_plot$prop_white,
    col = "white",
    cex = 2.5,
    pch = 19
  )
  points(
    x = c(
      1:4
    ) + my_jitter[1],
    y = to_plot$prop_white,
    col = my_pal[1],
    cex = 1.7,
    pch = 19
  )
  ### black plot ####
  lines(
    x = c(
      1:4
    ) + my_jitter[2],
    y = to_plot$prop_black,
    col = scales::alpha(my_pal[2], 0.5),
    lwd = 2
  )
  
  points(
    x = c(
      1:4
    ) + my_jitter[2],
    y = to_plot$prop_black,
    col = "white",
    cex = 2.5,
    pch = 19
  )
  points(
    x = c(
      1:4
    ) + my_jitter[2],
    y = to_plot$prop_black,
    col = my_pal[2],
    cex = 1.7,
    pch = 19
  )
  ### asian plot ####
  lines(
    x = c(
      1:4
    ) + my_jitter[3],
    y = to_plot$prop_asian,
    col = scales::alpha(my_pal[3], 0.5),
    lwd = 2
  )
  
  points(
    x = c(
      1:4
    ) + my_jitter[3],
    y = to_plot$prop_asian,
    col = "white",
    cex = 2.5,
    pch = 19
  )
  points(
    x = c(
      1:4
    ) + my_jitter[3],
    y = to_plot$prop_asian,
    col = my_pal[3],
    cex = 1.7,
    pch = 19
  )
  ### latino ####
  lines(
    x = c(
      1:4
    ) + my_jitter[4],
    y = to_plot$prop_latino,
    col = scales::alpha(my_pal[4], 0.5),
    lwd = 2
  )
  
  points(
    x = c(
      1:4
    ) + my_jitter[4],
    y = to_plot$prop_latino,
    col = "white",
    cex = 2.5,
    pch = 19
  )
  points(
    x = c(
      1:4
    ) + my_jitter[4],
    y = to_plot$prop_latino,
    col = my_pal[4],
    cex = 1.7,
    pch = 19
  )

  legend(
    #x = 0.5,
    #y = 1.1,
    "right",
    legend = c("White", "Black", "Asian", "Latino"),
    pch = 19,
    cex = 1.2,
    pt.cex = 1.5,
    col = my_pal[1:4],
    bty = "n"
  )
}
## city rank ####

race_rank <- read.csv(
  "./data/segregation_metrics/city-level-race.csv"
)


race_rank <- race_rank[order(race_rank$M, decreasing = TRUE),]
race_rank$rank <- order(
  race_rank$M,
  decreasing = TRUE
)

{
  bbplot::blank(xlim = c(0.5,nrow(race_rank)+0.5), ylim = c(0,0.6), xaxs = "i", bty = "l")
  v <- c(1, 5, 10, 15, 20)
  bbplot::axis_blank(1, minor = FALSE, at = v)
  bbplot::axis_blank(2)
  bbplot::axis_text(
    side = 1,
    at = v,
    text = v,
    line = 0.75,
    cex = 1
  )
  bbplot::axis_text(
    "Rank",
    side = 1,
    line = 2.65,
    cex = 1.5
  )
  bbplot::axis_text(
    side = 2, line = 0.55, las = 1
  )
  bbplot::axis_text(
    "City-level\nsegregation score",
    side = 2,
    line = 2.75,
    cex = 1.5
  )
  points(
    x = 1:nrow(race_rank),
    y = race_rank$M,
    col = my_pal[5],
    lwd = 2,
    cex = 1.2,
    pch = 19
  )
    
}
}
dev.off()


