"""Transfer observed time & bearing errors jointly, including rare anomalous picks."""
import sys
import requests
import numpy as np
import pandas as pd
from arrivals import G,H01,crossing
from station import assemble,download,local,YEARS
from inputs import DATA,OUT

USGS = "https://earthquake.usgs.gov/fdsnws/event/1/query?format=csv&starttime=2004-01-01&endtime=2024-01-01&minlatitude=-60&maxlatitude=-15&minlongitude=62&maxlongitude=112&minmagnitude=4&orderby=time-asc"
SECTORS = {"near":(245,290,1000,3000), "wide":(230,310,1000,5000),
           "tight":(255,280,1200,2600), "direction":(255,280,1000,5000)}
MODELS = {"sea":(0.,18400.),"GAproxy":(12.192,18420.),"short":(12.192,18450.)}


def match_usgs(df):
    file = DATA/"usgs.csv"
    if not file.exists():
        r = requests.get(USGS,timeout=180)
        r.raise_for_status()
        if not r.content.startswith(b"time,latitude"):
            raise ValueError("missing USGS CSV")
        file.write_bytes(r.content)
    cat = pd.read_csv(file)
    cat["when"] = pd.to_datetime(cat.time,utc=True,format="ISO8601").dt.tz_localize(None)
    cat = cat[(cat.type=="earthquake")&(cat.status=="reviewed")]
    times = cat.when.to_numpy()
    matches = []
    for i,row in df.iterrows():
        found = np.flatnonzero(abs(times-np.datetime64(row.origin))<=np.timedelta64(30,'s'))
        good = []
        for k in found:
            e = cat.iloc[k]
            _,_,m = G.inv(row.lon,row.lat,e.longitude,e.latitude)
            if m<=75000:
                good.append((e,m))
        if len(good)==1:
            e,m = good[0]
            a,_,d = G.inv(H01[1],H01[0],e.longitude,e.latitude)
            dur = (row.arrival-e.when).total_seconds()
            matches.append([i,e.id,e.mag,m/1000,d/1000,a%360,(row.measured-a+180)%360-180,d/dur,e.when])
    us = pd.DataFrame(matches,columns="idx usid mag separation km bearing error speed origin".split()).set_index('idx')
    # Do not count ambiguous duplicates in either direction.
    us = us[~us.usid.duplicated(keep=False)]
    return df.loc[us.index,["event","measured","arrival","snr"]].join(us)


def margins(df):
    # For each recorded error pair, infer the underlying azimuth yielding
    # 268.24 measured. The apparent speed already includes origin/pick error.
    out = df.copy()
    for key,(h,bto) in MODELS.items():
        ranges = np.array([crossing(268.24-e,h,bto) for e in out.error])
        out[key] = (2342.-1169.)-ranges*1000/out.speed
        # Alternative: retain absolute time residual in seconds at 1482 m/s.
        residual = out.km*(1000/out.speed-1/1.482)
        out[key+"_fixed"] = 1173.-ranges/1.482-residual
    return out


def report(sets):
    rows=[]
    for label,df in sets.items():
        for sector,(lo,hi,near,far) in SECTORS.items():
            sub=df[df.bearing.between(lo,hi)&df.km.between(near,far)]
            for key in list(MODELS)+["sea_fixed","short_fixed"]:
                d=sub[key]
                v = [label,sector,key,len(sub),d.count(),sum(d>=0),sum(d>=8),sum(d>=5),
                     d.median(),d.quantile(.975),d.max(),sub.speed.median(),sub.speed.max(),
                     sub.error.min(),sub.error.max(),sub.origin.dt.year.nunique()]
                rows.append(v)
    return pd.DataFrame(rows,columns=("catalog sector arc n valid at29 at37 at37plus3 median_s q975_s max_s "
                                      "median_mps max_mps min_err max_err years").split())


def main(preview=False):
    if not preview:
        download()
    df=assemble([y for y in YEARS if local(y,'ISF2').exists()] if preview else YEARS)
    print("unique IDs",df.event.nunique(),"rows",len(df))
    df=df[df.measured.notna()&~df.event.duplicated(keep=False)].copy()
    print("finite angles and unique events",len(df))
    us=match_usgs(df)
    print("USGS joined",len(us))
    def wide(frame):
        return margins(frame[frame.bearing.between(230,310)&frame.km.between(1000,5000)])
    base = wide(df)
    sets = {"USGS":wide(us),"ISC":base[base.agency=="ISC"],"all":base,
            "slow70_80":base[base.slow.between(70,80)]}
    tab=report(sets)
    print(tab[tab.sector.isin(["near","wide"])].round(2).to_string(index=False))
    print(sets['USGS'].nlargest(5,'sea')[['event','usid','speed','error','bearing','km','sea','short']].round(3).to_string(index=False))
    if not preview:
        tab.to_csv(OUT/"analogues.csv",index=False,float_format="%.5f")
        for key in ("USGS","all"):
            frame=sets[key]
            frame.to_csv(DATA/(key+"_events.csv"),index=False)
            keep = (frame.bearing.between(245,290)&frame.km.between(1000,3000)) | (frame.short>=0)
            frame.loc[keep].to_csv(OUT/(key+"_examples.csv"),index=False,float_format="%.5f")


if __name__=="__main__":
    main("preview" in sys.argv)
