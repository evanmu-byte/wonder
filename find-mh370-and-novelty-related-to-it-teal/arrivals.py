"""Re-evaluate Table 1 of Kadri, Scientific Reports 14 (2024) 10102, using WGS84.

Published times and bearings are inputs, not new acoustic detections.
"""
import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize_scalar
from coverage_check import G, ECEF, SAT, GES, OUT, arc

# Time mm:ss UTC on March 8, azimuth deg clockwise from north and published delay min.
TABLE = [
    ("38:29",261.24,-3.68),("39:02",268.24,0),("39:53",256.77,-4.27),
    ("40:34",303.28,3.60),("41:43",309.96,4.03),("42:02",253.66,3.93),
    ("45:36",311.98,7.70),("47:04",343.16,-2.30),("48:55",291.13,11.77),
    ("49:41",234.67,np.nan),("49:58",260.41,7.43),("51:50",320.40,12.72),
    ("52:36",329.51,11.10),("52:36",324.26,12.65),("52:50",274.84,14.15),
    ("53:31",257.58,9.75),("53:38",315.46,15.32),("54:30",306.18,17.10),
    ("55:07",314.15,16.95)]
H01 = (-34.893,114.154)
ALT_RECEIVERS = [H01,(-34.8985,114.1338),(-34.8832,114.1361),(-34.892,114.141)]
T7 = 1169
C = 299792.458


def seconds(time):
    m,s = map(int,time.split(':'))
    return 60*m+s


def dest(distance_km, bearing, origin=H01):
    lon,lat,_ = G.fwd(origin[1],origin[0],bearing,distance_km*1000)
    return lat,lon


def range_residual(lat,lon,h=0,bto=18400,sat=SAT):
    r = (bto+495679)*1e-6*C/2 - np.linalg.norm(sat-GES)
    return np.linalg.norm(np.array(ECEF.transform(lon,lat,1000*h))/1000-sat)-r


def crossing(az,h=0,bto=18400,receiver=H01):
    """Near branch using minimum slant range to bracket the first intersection."""
    def f(d):
        return range_residual(*dest(d,az,receiver),h,bto)
    m = minimize_scalar(f,method="bounded",bounds=(0,12000))
    if m.fun>0:
        return np.nan
    return brentq(f,0,m.x)


def all_rows():
    rows = []
    for t,az,delay in TABLE:
        dt = seconds(t)-T7
        d = crossing(az)
        if np.isfinite(d):
            lat,lon = dest(d,az)
            assert abs(lon-arc(lat))<1.e-6
        else:
            lat,lon = np.nan,np.nan
        rows.append([t,az,delay,lat,lon,d,1000*d/dt,dt-d/1.5,dt-d/1.48,
                     dt-d/1.475,dt-d/1.49,d/(dt-60*delay)*1000])
    keys = "mmss az published_min lat lon range_km required_mps delay1500_s delay1480_s delay1475_s delay1490_s implied_paper_mps"
    return pd.DataFrame(rows,columns=keys.split())


if __name__=="__main__":
    df = all_rows()
    print(df[["mmss","az","published_min","lat","range_km","required_mps","delay1500_s","implied_paper_mps"]].round(2).to_string(index=False))
    df.to_csv(OUT/"arrivals.csv",index=False,float_format="%.6f")
