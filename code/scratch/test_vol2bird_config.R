# create a configuration instance
config <- vol2bird_config()
config$clutterMap <- "/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/clutter/KLOT_clutter_2015.h5"
config$useClutterMap <- TRUE
config$useMistNet <- FALSE

config

example_vptest <- vol2bird(
  f,
  config = config
)
