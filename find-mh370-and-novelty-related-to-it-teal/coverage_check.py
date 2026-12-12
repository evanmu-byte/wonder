"""Reconstruct Violet's R95 grid and evaluate recorder unions at the source."""
from math import floor
import numpy as np
import pandas as pd
from pyproj import Geod, Transformer
from scipy.signal import butter, sosfiltfilt, resample_poly
from inputs import Recordings, PERTH, HZ, OUT

G = Geod(ellps="WGS84")
ECEF = Transformer.from_crs("EPSG:4979", "EPSG:4978", always_xy=True)
GES = np.array([-2368.8, 4881.1, -3342.0])
SAT = np.array([18178.4, 38050.8, 390.5]) + np.array([-.9, .9, 49.5]) * (31 / 600)
CASES = dict(A=(1177,1266,1.475,1.490), B=(1177,1357,1.475,1.490), C=(1169,1500,1.470,1.500))
SITES = dict(strip=(-34.867,92.542), north=(-33.8739,94.4541), south=(-37.94,87.83))


def arc(lat, h=0, bto=18400, sat=SAT):
    """Closed-form longitude on the eastern branch. Heights and distances in km."""
    r = (bto+495679)*1e-6*299792.458/2 - np.linalg.norm(sat-GES)
    rad, _, z = np.array(ECEF.transform(0., float(lat), h*1000))/1000
    rho = np.hypot(*sat[:2])
    coslon = (rho*rho+rad*rad+(sat[2]-z)**2-r*r)/(2*rho*rad)
    return np.degrees(np.arctan2(sat[1],sat[0])+np.arccos(coslon))


def km(a,b):
    return G.inv(a[1], a[0], b[1], b[0])[2]/1000


def levels(x):
    """R95 detector, independent implementation of the specified filter and statistic."""
    # scipy decimate FIR uses 20*q+1 taps with Hamming window.
    for q in (5,6):
        x = resample_poly(x,1,q,window="hamming")
    s = butter(4,[.05,.15],btype="bandpass",output="sos")
    y = sosfiltfilt(s, x)
    db = 10*np.log10((y[:len(y)//200*200].reshape(-1,200)**2).mean(axis=1))
    base = np.median(db[2:-2])
    z = (db-base)/(1.4826*np.median(abs(db[2:-2]-base)))
    return z


def schedule(rec):
    records = []
    for i in PERTH:
        for t,file in rec.times[i]:
            if t > 5100:
                break
            x = rec.read(file)
            records.append((i,t,len(x)/HZ,levels(x)))
    return sorted(records,key=lambda r:r[1])


def legacy(p, case, logs, stations):
    """Match R95: both projected to 3315, whole-second truncation at both ends."""
    t0,t1,c0,c1 = case
    d = km(p,stations[3315])
    a,b = t0+d/c1,t1+d/c0
    count = floor(b-a)
    covered = set()
    peak = -np.inf
    for _,t,_,z in logs:
        # Compare index sets instead of filling a Boolean time series.
        bins = range(max(2,int(a-t)), min(len(z)-2,int(b-t)+1))
        for j in bins:
            k = j+int(t-a)
            if 0 <= k < count:
                covered.add(k)
            peak = max(peak,z[j])
    return len(covered)/count,peak if covered else np.nan


def union(spans, t0, t1):
    """Total exact length within [t0,t1] and largest uncovered interval."""
    end = t0
    holes = []
    for a,b in sorted(spans)+[(t1,t1)]:
        a,b = max(a,t0),min(b,t1)
        if b >= a:
            holes.append(max(0.,a-end))
            end = max(end,b)
    return 1-sum(holes)/(t1-t0),max(holes)


def exposure(p, case, logs, stations, trim=2, margin=0, speeds=101):
    """Fraction of impact seconds sampled given common effective c, per-station ranges.
    Margin erodes BOTH edges independently (sufficient for all clock offsets).
    """
    t0,t1,c0,c1 = case
    dist = {i:km(p,stations[i]) for i in PERTH}
    ans = []
    for c in np.linspace(c0,c1,speeds):
        spans = [(t+trim+margin-dist[i]/c,t+dur-trim-margin-dist[i]/c) for i,t,dur,z in logs]
        ans.append(union(spans,t0,t1))
    f,gap = np.array(ans).T
    return [f.min(), f.mean(), f.max(), gap.max()]


def main():
    rec = Recordings()
    logs = schedule(rec)
    for i,t,dur,z in logs:
        if 1700 < t < 3400:
            print(i,t,t+dur,"usable",t+2,t+dur-2, "max z", max(z[2:-2]))
    rows = []
    for name,case in CASES.items():
        for la in np.arange(-40,-11.99,.25):
            p = la,arc(la)
            frac,peak = legacy(p,case,logs,rec.position)
            a,b,c,d = exposure(p,case,logs,rec.position)
            rows.append(dict(case=name,lat=la,lon=p[1],r95=frac,peak=peak,
                             min_fraction=a,avg_fraction=b,max_fraction=c,largest_gap_s=d))
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT/"grid.csv",index=False,float_format="%.7f")
    for name,g in frame.groupby("case"):
        print(name, (g.r95>=.95).sum(),(g.r95==0).sum(),g.peak[g.r95>=.95].max(),
              "speed floor>=95%, any=0", (g.min_fraction>=.95).sum(),(g.max_fraction==0).sum())
        print("zero:",list(map(float,g.lat[g.r95==0])))
    rows = []
    for name,p in SITES.items():
        for case in CASES:
            for trim,margin in [(0,0),(2,0),(2,4)]:
                values = exposure(p,CASES[case],logs,rec.position,trim,margin,1001)
                rows.append([name,case,trim,margin,*values])
    table = pd.DataFrame(rows,columns=["site","case","trim_s","clock_s","min","mean","max","max_gap_s"])
    print(table.to_string(index=False,float_format=lambda a:f"{a:.4f}"))
    table.to_csv(OUT/"sites.csv",index=False,float_format="%.8f")
    for name,p in SITES.items():
        d1,d2=[km(p,rec.position[i]) for i in PERTH]
        print(name,d1,d2,"handoff raw overlap in source seconds",3008.4665-3003.354+(d2-d1)/1.48)
    assert union([(4,5),(0,3),(2,4)],0,5)==(1.,0.)
    assert union([(1,2),(3,4)],0,4)==(.5,1.)


if __name__=="__main__":
    main()
