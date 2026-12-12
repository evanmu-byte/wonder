"""Independent cartographic check and stress tests on acoustic timing."""
import itertools
import json
from scipy.interpolate import CubicSpline
import pandas as pd
import numpy as np
from scipy.optimize import brentq
from arrivals import H01, ALT_RECEIVERS, G, OUT, all_rows, dest, crossing, seconds, T7
from inputs import DATA, fetch

GA = "https://services1.arcgis.com/wfNKYeHsOyaFyPw3/arcgis/rest/services/7thArc_SingleLine/FeatureServer/0/query?where=1%3D1&outFields=%2A&outSR=4326&f=geojson"
HASH = "5932f92aa73d53a8bd10e8cc1330416d1c6fb1fad4efdff62ecbe8f64dd79f69"


def survey_line():
    path = DATA/"ga.geojson"
    fetch(GA,path,HASH)
    coords = json.loads(path.read_bytes())['features'][0]['geometry']['coordinates']
    lon,lat = np.array(coords)[::-1].T
    return CubicSpline(lat,lon,extrapolate=False)


def ga_crossing(az,line,receiver=H01):
    def f(d):
        lat,lon = dest(d,az,receiver)
        return lon-line(lat)
    prev = f(0.)
    for d in range(20,12001,20):
        v = f(d)
        if v<=0 and prev>0:
            return brentq(f,d-20,d)
        prev = v
    return np.nan


def audit():
    line = survey_line()
    df = all_rows()
    df["ga_km"] = [ga_crossing(a,line) for a in df.az]
    dt = df.mmss.apply(seconds)-T7
    for model,key in (("ga","ga_km"),("sea","range_km")):
        d = df[key]
        speed = 1000*d/(dt-df.published_min*60)
        df[model+"_implied_mps"] = speed
        others = np.array([speed.drop(i).median() for i in speed.index])
        df[model+"_loo_s"] = dt-1000*d/others-60*df.published_min
        med = speed.median()
        residual = dt-1000*d/med-60*df.published_min
        df[model+"_mismatch_s"] = residual
        print(model,"median",med,"median abs error",np.nanmedian(np.abs(residual)),
              "within 5 s",sum(abs(residual)<=5))
    print(df[["mmss","az","ga_km","ga_implied_mps","ga_mismatch_s","sea_mismatch_s"]].round(2).to_string(index=False))
    df.to_csv(OUT/"comparison.csv",index=False,float_format="%.7f")
    return df


def stress():
    # Bounding-box corners, centre included on azimuth. No probability model.
    rows = []
    for az, h, bto, station in itertools.product([267.74,268.24,268.74],[0,12.192],
                                                [18350,18450],ALT_RECEIVERS):
        d = crossing(az,h,bto,station)
        rows.append([az,h,bto,*station,d,1000*d/1173,1000*d/(1173-8+3),
                     1173-8+3-d/1.500])
    res = pd.DataFrame(rows,columns="az h_km bto_us lat lon km speed_at_29 speed_at_37_pick_plus3 margin1500_s".split())
    print(res.iloc[res.km.argmin()])
    res.to_csv(OUT/"corners.csv",index=False,float_format="%.6f")
    for c in (1.475,1.48,1.49,1.5,1.57):
        for t in (1169,1177):
            try:
                az = brentq(lambda a: crossing(a)-(2342-t)*c,255,290)
                print(c,t,az,"shift",az-268.24)
            except ValueError:
                print("No crossing in bracket",c,t)
    d = crossing(268.24)
    print("if reported time were one minute later",1000*d/(1173+60))
    print("if 42:02 sign reversed",1000*crossing(253.66)/(seconds("42:02")-T7+3.93*60))


if __name__=="__main__":
    audit()
    stress()
