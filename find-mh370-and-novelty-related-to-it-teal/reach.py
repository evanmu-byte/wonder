"""Necessary conditions on Table 1 without assuming a post-arc track.

This conservative relaxation bounds possible impact time. Passing it does not
prove the existence of a trajectory, let alone identify an acoustic source.
"""
import sys
import numpy as np
import pandas as pd
from arrivals import ALT_RECEIVERS, TABLE, SAT, GES, ECEF, G, C, OUT

# Ground receipt seconds as published. Allow arrival-pick stress separately.
T1,T2 = 1169.416,1177.443
V2 = 13800*.3048/60/1000  # km/s: low edge of Holland (2018) Table VII at T2
NOMINAL = (18400+495679)*1.e-6*C/2-np.linalg.norm(SAT-GES)

# c_min, c_max (km/s), azimuth halfwidth deg, pick error s,
# BTO error us, first maximum height km, ground speed cap km/s
SCENARIOS = {
    "channel":(1.475,1.490,.5,3.,50.,12.192,.300),
    "wider":(1.470,1.500,.5,3.,50.,12.192,.300),
    "bearing2":(1.470,1.500,2.,3.,50.,12.192,.300),
    "bearing5":(1.470,1.500,5.,3.,50.,12.192,.300),
    "paper_c":(1.430,1.570,.5,3.,50.,12.192,.300),
    "stress":(1.465,1.505,2.,8.,75.,13.0,.400),
    "slower":(1.475,1.49,.5,3.,50.,10.668,.220),
}


def time_bounds(t,az,case,ds=.5,da=.2,sustained=False,rate=V2,loss=0.):
    cmin,cmax,err,pick,dbto,h,v = case
    dt = t-T1
    # Grid d only. For each distance choose the possible emission interval
    # compatible with the full ranges of c, pick and subgrid distance.
    maxpath = (dt+pick-(T2-T1))*cmax
    # For sustained case, even allowing no height loss over the first 8 s,
    # the finite altitude budget implies a lower bound on acoustic range.
    end = T2-T1+(h-loss)/rate if sustained else dt+pick
    startpath = max(0.,(dt-pick-end)*cmin)
    d = np.arange(startpath,maxpath+ds,ds)
    lo = np.maximum(T2-T1,dt-pick-(d+.5*ds)/cmin)
    hi = dt+pick-np.maximum(0,d-.5*ds)/cmax
    hi = np.minimum(hi,end)
    hmin = loss+np.maximum(0.,lo-(T2-T1))*rate if sustained else 0.
    angles = np.linspace(az-err,az+err,int(np.ceil(2*err/da))+1)
    d,theta = np.meshgrid(d,angles)
    subgrid = .5*ds + np.radians(.5*da)*d
    if sustained:
        # Horizontal derivative bound for short paths (derivation in REACH.md).
        assert end*v+subgrid.max()<100
        assert dbto<=75. and h<=13.
    factor = .81 if sustained else 1.003
    best = np.inf
    early,late = np.inf,-np.inf
    for lat0,lon0 in ALT_RECEIVERS:
        lon,lat,_ = G.fwd(np.full_like(d,lon0),np.full_like(d,lat0),theta,d*1000.)
        def slant(height):
            xyz = np.array(ECEF.transform(lon,lat,np.full_like(d,1000*height)))*.001
            return np.sqrt(((xyz-SAT[:,None,None])**2).sum(axis=0))
        hyp = slant(hmin)
        low = slant(h)
        # All trial points have a positive elevation satellite. Range decreases
        # monotonically between h=0 and hmax (minimum is far above hmax).
        assert np.all(hyp[:,hi>=lo]>=low[:,hi>=lo]-1.e-7)
        gap = np.maximum(0.,np.maximum(low-NOMINAL,NOMINAL-hyp)-dbto*1.e-6*C/2)
        need = np.maximum(0.,gap/factor-subgrid)
        ok = hi>=lo
        best = min(best,float(np.min((need-v*hi)[:,ok])))
        lower = np.maximum(lo,need/v)
        feasible = lower<=hi
        if feasible.any():
            early=min(early,float(np.min(lower[feasible])))
            late=max(late,float(np.max(np.broadcast_to(hi,d.shape)[feasible])))
    if late<0:
        return dict(early_s=np.nan,late_s=np.nan,miss_km=best,fraction=np.nan)
    # Even allow zero altitude loss between messages. Compare maximum possible
    # average descent after last burst vs the low edge of the instantaneous rate.
    post = early-(T2-T1)
    return dict(early_s=early,late_s=late,miss_km=0.,
                fraction=h/(post*V2) if post>.000001 else np.inf)


def main(quick=False):
    rows=[]
    from arrivals import seconds
    for name,case in SCENARIOS.items():
        for t,a,_ in TABLE:
            if quick and a not in (268.24,303.28,309.96,306.18):
                continue
            x=time_bounds(seconds(t),a,case)
            limited=time_bounds(seconds(t),a,case,sustained=True)
            rows.append(dict(scenario=name,mmss=t,az=a,**x,
                             sustained_miss_km=limited["miss_km"],
                             sustained_early=limited["early_s"],sustained_late=limited["late_s"]))
        print(name,flush=True)
    df=pd.DataFrame(rows)
    print(df[(df.scenario=="channel")|((df.az==268.24)&(df.scenario!="channel"))].round(3).to_string(index=False))
    if not quick:
        df.to_csv(OUT/"reach.csv",index=False,float_format="%.6f")


if __name__=="__main__":
    main("quick" in sys.argv)
