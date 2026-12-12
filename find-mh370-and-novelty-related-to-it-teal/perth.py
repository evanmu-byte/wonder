"""Test the independently predicted 3376 window against local receiver noise."""
import numpy as np
import pandas as pd
from inputs import OUT,DATA,HZ,Recordings
from pressure import FS,STRIDE,BANDS,DURATIONS,low,pressure,response,windows,db,robust
from turn import change,SCENARIOS


def main():
    rec=Recordings()
    bounds=change(SCENARIOS['channel'])
    first,last=bounds["perth_first"],bounds["perth_last"]
    i=3376
    start,file = rec.times[i][2]
    assert file.endswith("531A65A5.DAT")
    raw=low(rec.read(file))
    cal=response(low(rec.read(rec.calibration[i]))[10*FS:-5*FS],rec.sensitivity[i])
    rows=[]
    for lo,hi in BANDS:
        y=pressure(raw,cal,lo,hi)[3*FS:-3*FS]
        for dur in DURATIONS:
            lev=db(windows(y,dur))
            m,s=robust(lev)
            z=(lev-m)/s
            times=start+3+np.arange(len(lev))*STRIDE/FS+dur/2
            assert times.min()<=first and times.max()>=last
            use=(times>=first)&(times<=last)
            j=np.flatnonzero(use)[np.argmax(z[use])]
            # Sliding same-width windows entirely before the predicted interval.
            # Windows overlap. Use only as an empirical descriptive rank.
            n=use.sum()
            refs=np.lib.stride_tricks.sliding_window_view(z[times<first-dur],n)[::4].max(axis=1)
            rows.append([lo,hi,dur,first,last,times[j],lev[j],m,z[j],(refs>=z[j]).sum(),len(refs)])
    df=pd.DataFrame(rows,columns="lo hi dur_s first_s last_s peak_s peak_dB median_dB z ref_ge refs".split())
    print(df.round(3).to_string(index=False))
    df.to_csv(OUT/"perth.csv",index=False,float_format="%.5f")


if __name__=="__main__":
    main()
