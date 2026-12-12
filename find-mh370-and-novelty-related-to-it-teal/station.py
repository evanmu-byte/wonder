"""Join ISC origin fields and measured T-phase angles by station and arrival time."""
from datetime import datetime
import sys
import numpy as np
import pandas as pd
from station_download import YEARS,local,download
from arrivals import H01,G,OUT


def stamp(s):
    return datetime.fromisoformat(s.strip().replace('/','-'))


def number(s):
    return float(s.strip() or 'nan')


def paired(year):
    obs = []
    for line in local(year,'ISF2').read_text(errors="replace").splitlines():
        if line[10:15] == 'H01W1' and line[29:37].strip()=='T':
            obs.append((stamp(line[38:61]),number(line[68:73]),number(line[80:85]),number(line[95:101])))
    out = []
    ids = set()
    unmatched = []
    for line in local(year,'CSV').read_text(errors="replace").splitlines():
        c = [s.strip() for s in line.split(',')]
        if len(c)<25 or not c[0].isdigit() or c[3]!='H01W1' or c[11]!='T':
            continue
        when = stamp(c[13]+'T'+c[14])
        idx = int(c[0]),when
        if idx in ids:
            continue
        ids.add(idx)
        match = [row for row in obs if abs((row[0]-when).total_seconds())<=.011]
        if len(match)!=1:
            unmatched.append(idx)
            continue
        t,az,slow,snr = match[0]
        origin = stamp(c[20]+'T'+c[21])
        lat,lon = map(float,c[22:24])
        bearing,_,metres = G.inv(H01[1],H01[0],lon,lat)
        bearing %= 360
        duration = (t-origin).total_seconds()
        error = (az-bearing+180)%360-180
        out.append([idx[0],origin,c[1],c[19],lat,lon,number(c[24]),t,az,slow,snr,metres/1000,
                    bearing,error,duration,metres/duration])
    print(year,"CSV",len(ids),"ISF2",len(obs),"matched",len(out),"unmatched",len(unmatched))
    assert len(out)>.97*len(ids)
    return pd.DataFrame(out,columns="event origin kind agency lat lon depth_km arrival measured slow snr km bearing error seconds speed".split())


def assemble(years=YEARS):
    return (pd.concat([paired(y) for y in years],ignore_index=True)
            .drop_duplicates(["event","arrival"]).sort_values('origin').reset_index(drop=True))


def stats(df):
    print("total",len(df),"finite az",df.measured.count())
    print(df.groupby(["kind","agency"]).size().to_string()[:300])
    for label,lo,hi,minr,maxr in [("regional",230,310,1000,5000),("target",245,290,1000,3000),
                                  ("tight",255,280,1200,2600),("NW",290,325,1000,3000)]:
        sub = df[(df.kind=="se")&(df.agency=="ISC")&df.bearing.between(lo,hi)&
                 df.km.between(minr,maxr)&df.measured.notna()]
        print(label,len(sub))
        if len(sub):
            print(sub[["speed","error"]].quantile([0,.025,.5,.975,1]).round(2).T.to_string())


if __name__=="__main__":
    if "preview" in sys.argv:
        df = assemble([y for y in YEARS if local(y,"ISF2").exists()])
    else:
        download()
        df = assemble()
    stats(df)
    df.to_csv('data/paired.csv',index=False)
