# load packages
library(keyring)
library(httr)
library(sf)

#keyring::key_set(service = "wind", username = "mfj", keyring = "login")

# create bounding box - using a random cook county roads file for now
# read shapefile
cook_roads <- st_read("/Users/mjimenez/Downloads/tl_2019_17031_roads/tl_2019_17031_roads.shp")
# set bounding box
bbox <- st_bbox(cook_roads)
# check bbox to make sure bounds are numeric (i.e. not NAs)
bbox
# convert bbox to WKT polygon
wkt <- sprintf(
  "POLYGON((%f %f, %f %f, %f %f, %f %f, %f %f))",
  bbox["xmin"], bbox["ymin"],
  bbox["xmin"], bbox["ymax"],
  bbox["xmax"], bbox["ymax"],
  bbox["xmax"], bbox["ymin"],
  bbox["xmin"], bbox["ymin"]
)

# set url
url <- paste0(
  "https://developer.nrel.gov/api/wind-toolkit/v2/wind/wtk-conus-5min-v1-0-0-download.json?api_key=",
  keyring::key_get(
    "wind",
    "mfj"
  )
)



# if key needed for function
#browseURL("https://developer.nrel.gov/docs/wind/wind-toolkit/wtk-conus-5min-v2-0-0-download/")

# set payload
payload <- list(
  api_key  = keyring::key_get("wind", "mfj"),
  wkt      = wkt,
  attributes = "winddirection_10m",
  names    = "2018",
  interval = "15",
  email    = "migfjimenez@gmail.com"
)

# send request
res <- POST(url, body = payload, encode = "form")
content_text <- content(res, "text", encoding = "UTF-8")
cat(content_text) 

