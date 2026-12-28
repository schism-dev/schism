#!/bin/bash
##lookback (days)
#usace
wget -O BON.Flow-Out.Ave.1Hour.txt --no-check-certificate "https://www.nwd-wc.usace.army.mil/dd/common/web_service/webexec/csv?id=BON.Flow-Out.Ave.1Hour.1Hour.CBT-REV:units=kcfs&lookback=10&timeformat=%d-%b-%Y%20%H:%M"

#usgs stations
start_date=`date --date="3 day ago" +%F`
echo $start_date
end_date=$(date "+%F")
echo $end_date
wget -O usgs_flow_14211720.csv --no-check-certificate "https://api.waterdata.usgs.gov/ogcapi/v1/collections/continuous/items?monitoring_location_id=USGS-14211720&parameter_code=00060&datetime=${start_date}T08:00:00-07:00/${end_date}T08:00:00-07:00&limit=10000&f=csv"
wget -O usgs_flow_14220500.csv  --no-check-certificate "https://api.waterdata.usgs.gov/ogcapi/v1/collections/continuous/items?monitoring_location_id=USGS-14220500&parameter_code=00060&datetime=${start_date}T08:00:00-07:00/${end_date}T08:00:00-07:00&limit=10000&f=csv"
wget -O usgs_flow_14243000.csv --no-check-certificate "https://api.waterdata.usgs.gov/ogcapi/v1/collections/continuous/items?monitoring_location_id=USGS-14243000&parameter_code=00060&datetime=${start_date}T08:00:00-07:00/${end_date}T08:00:00-07:00&limit=10000&f=csv"

#fraser river
wget -O fraser_river_08MF005_hourly.csv --no-check-certificate "https://dd.meteo.gc.ca/today/hydrometric/csv/BC/hourly/BC_08MF005_hourly_hydrometric.csv"
