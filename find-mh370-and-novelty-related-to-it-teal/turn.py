"""Does the 00:40:34 timing survivor require a change in horizontal direction?"""
import numpy as np
from arrivals import ALT_RECEIVERS,G,ECEF,OUT,SAT,GES,C,crossing,dest,H01,range_residual
from coverage_check import km
from reach import NOMINAL,V2,T1,T2,SCENARIOS
import pandas as pd

T6 = 659.928
S6 = np.array([18177.5,38051.7,440.0])+np.array([.9,-.9,-49.5])*59.928/600
PC = (-31.842166666666667,115.01373333333333)


def change(case,da=.02,ds=.1):
    cmin,cmax,err,pick,dbto,h,v = case
    dt = 2434-T1
    end = T2-T1+h/V2
    r7 = NOMINAL - dbto*C*1.e-6/2
    r6 = (18040+dbto+495679)*C*1.e-6/2-np.linalg.norm(S6-GES)
    # Upper bound on sea-level slant at P6 using the T7 satellite state.
    # For southern positions, reducing positive satellite z decreases range.
    prev = r6 + h + np.linalg.norm(SAT[:2]-S6[:2])
    before = (r7-prev)/(v*(T1-T6))
    # Every source belongs to a distance/angle cell. Compute the maximum
    # sea-level satellite range at impact minus minimum at arc crossing.
    dist = np.arange((dt-pick-end)*cmin,(dt+pick-(T2-T1))*cmax+ds,ds)
    angles = np.linspace(303.28-err,303.28+err,int(np.ceil(2*err/da))+1)
    best = -np.inf
    first,last = np.inf,-np.inf
    for lat0,lon0 in ALT_RECEIVERS:
        for part in np.array_split(angles,int(np.ceil(len(angles)/20))):
            d,theta = np.meshgrid(dist,part)
            lon,lat,_ = G.fwd(np.full_like(d,lon0),np.full_like(d,lat0),theta,d*1000.)
            xyz = np.array(ECEF.transform(lon,lat,np.zeros_like(d)))*.001
            slant = np.sqrt(((xyz-SAT[:,None,None])**2).sum(axis=0))
            radius = .5*ds+np.radians(.5*da)*d
            earliest = np.maximum(T2-T1,dt-pick-(d+ds/2)/cmin)
            hmin = np.maximum(0,earliest-(T2-T1))*V2
            # 0.62 bounds the vertical derivative in the BTO interval.
            best = max(best,float(np.max(slant+radius-r7-.62*hmin)))
            # Independent speed uncertainty on the Perth path.
            _,_,dp = G.inv(lon,lat,np.full_like(d,PC[1]),np.full_like(d,PC[0]))
            latest = np.minimum(end,dt+pick-(d-ds/2)/cmax)
            first = min(first,float(np.min(T1+earliest+(dp*.001-radius)/cmax)))
            last = max(last,float(np.max(T1+latest+(dp*.001+radius)/cmin)))
    after = -best/(v*end)
    # For opposing projections at P7, gradient magnitude <= .80.
    angle = np.degrees(np.arcsin(before/.80)+np.arcsin(after/.80)) if min(before,after)>0 and max(before,after)<=.80 else np.nan
    return dict(min_pre_gain=r7-prev,max_post_gain=best,pre=before,post_reversal=after,
                min_angle=angle,perth_first=first,perth_last=last)


def example():
    az = 303.28
    v1 = 3500*.3048/60/1000
    h = 12.192
    duration = T2-T1+(h-.5*(V2+v1)*(T2-T1))/V2
    d7 = crossing(az,h)
    d = (2434-T1-duration)*1.48
    p,q = dest(d7,az),dest(d,az)
    assert abs(range_residual(*p,h))<1e-6
    print("timing-only example",p,q,duration,km(p,q)/duration*1000,T1+duration+km(q,PC)/1.48)


if __name__=="__main__":
    rows = []
    for name in ("channel","wider","slower","bearing2"):
        rows.append(dict(scenario=name,**change(SCENARIOS[name])))
    tab=pd.DataFrame(rows)
    print(tab.to_string(index=False))
    tab.to_csv(OUT/"turn.csv",index=False,float_format="%.7f")
    example()
