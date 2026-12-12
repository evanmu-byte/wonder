"""Check corner behaviour, grid resolution and conditional descent ceilings."""
import pandas as pd
import numpy as np
from reach import SCENARIOS, T2,T1, V2, OUT, time_bounds
from arrivals import seconds
from turn import change


def evaluate():
    rows = []
    candidates=[("39:02",268.24),("40:34",303.28),("41:43",309.96),("54:30",306.18)]
    for scenario in ("channel","wider","slower"):
        case=SCENARIOS[scenario]
        for time,a in candidates:
            for ds,da in [(.5,.2),(.125,.05)]:
                y=time_bounds(seconds(time),a,case,ds=ds,da=da,sustained=True)
                rows.append([scenario,time,ds,da,13800,0.,y["miss_km"],y["early_s"],y["late_s"]])
        for rate in [13800,14800,14900,15900,16500,17600]:
            # Two conservative assumptions about what happened over the first 8 s.
            for loss in (0.,.3):
                y=time_bounds(2434,303.28,case,ds=.25,da=.1,sustained=True,
                              rate=rate*.3048/60000,loss=loss)
                rows.append([scenario,"40:34",.25,.1,rate,loss,y["miss_km"],y["early_s"],y["late_s"]])
    frame=pd.DataFrame(rows,columns="scenario mmss ds da fpm loss_km miss_km early_s late_s".split())
    frame.to_csv(OUT/"refinements.csv",index=False,float_format="%.6f")
    print(frame[(frame.scenario=="channel")&(frame.mmss=="40:34")].round(3).to_string(index=False))


if __name__=="__main__":
    evaluate()
