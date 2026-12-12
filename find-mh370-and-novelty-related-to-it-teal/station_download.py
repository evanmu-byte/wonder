"""Slow, serial, cached ISC station queries in two complementary formats."""
import time
from datetime import datetime, timezone
import requests
from inputs import DATA

BASE = "https://www.isc.ac.uk/cgi-bin/web-db-run"
FOLDER = DATA / "isc"
FOLDER.mkdir(exist_ok=True)
# Paired two-year windows working out from 2014.
YEARS = [2014,2012,2016,2010,2018,2008,2020,2006,2022,2004]


def params(year,fmt):
    return dict(request="STNARRIVALS",out_format=fmt,stnsearch="STN",sta_list="H01W1",
                phaselist="T",searchshape="RECT",bot_lat=-60,top_lat=-15,left_lon=62,right_lon=112,
                start_year=year,start_month=1,start_day=1,start_time="00:00:00",
                end_year=year+2,end_month=1,end_day=1,end_time="00:00:00")


def local(year,fmt):
    return FOLDER / f"H01W1-{year}.{fmt}"


def download(years=YEARS):
    wait = False
    for year in years:
        for fmt in ["CSV","ISF2"]:
            file = local(year,fmt)
            if file.exists():
                continue
            for attempt in range(3):
                if wait:
                    time.sleep(20*2**attempt)
                wait = True
                print(datetime.now(timezone.utc),year,fmt,flush=True)
                try:
                    resp = requests.get(BASE,params=params(year,fmt),timeout=(30,420))
                    resp.raise_for_status()
                    raw = resp.content
                    if b"Agencies whose data" not in raw or b"H01W1" not in raw or b"</html>" not in raw:
                        raise ValueError("Incomplete response or no data")
                    file.write_bytes(raw)
                    print(file,len(raw),flush=True)
                    break
                except (requests.RequestException, ValueError) as e:
                    print(e,flush=True)
                    if attempt == 2:
                        raise


if __name__=="__main__":
    download()
