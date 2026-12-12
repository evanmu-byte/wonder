"""Measured receiver sensitivity to transients, in estimated microPascal units.

Detector thresholds are fixed using other files from the same instrument.
Artificial signals are defined at the calibrated receiver output, in band.
"""
import sys
import numpy as np
import pandas as pd
from scipy.signal import resample_poly, welch
from scipy.ndimage import gaussian_filter1d
from scipy.fft import rfft, irfft, rfftfreq
from inputs import DATA, OUT, Recordings, HZ, PERTH

FS = 200
STRIDE = FS//4
BANDS = [(5,15),(15,60)]
DURATIONS = (1,8)
TEST = ("531A6479","531A65A5","531A6817","531A6929")
CALDB = -90.


def low(x):
    return resample_poly(x, 1, HZ//FS, window=("kaiser",8.))


def response(x, sensitivity, smooth=1):
    """The PSD ratio cancels analog gain, ADC scale and the resampling filter."""
    f,p = welch(x,fs=FS,nperseg=FS*4,noverlap=FS*2)
    pp = gaussian_filter1d(p,smooth/(f[1]-f[0]))
    return f, np.sqrt(10**((CALDB-sensitivity)/10)/pp)


def pressure(x, cal, lo, hi):
    # All pass inside band except for 1 Hz raised cosine edges.
    f = rfftfreq(len(x),1/FS)
    weight = .5-.5*np.cos(np.pi*np.clip(np.minimum(f-lo,hi-f),0.,1.))
    return irfft(rfft(x)*weight*np.interp(f,*cal),n=len(x))


def windows(x, dur):
    """1/4 s step windowed mean-square pressure including all alignments on that grid."""
    w = 4*dur
    q = (x[:len(x)//STRIDE*STRIDE].reshape(-1,STRIDE)**2).mean(axis=1)
    s = np.r_[0.,np.cumsum(q)]
    return (s[w:]-s[:-w])/w


def db(p):
    return 10*np.log10(p)


def robust(level):
    med = np.median(level)
    scale = 1.4826*np.median(np.abs(level-med))
    return med,scale


def baseline(r):
    rows, checks = [],[]
    traces = {}
    for i in PERTH:
        full = low(r.read(r.calibration[i]))[10*FS:-5*FS]
        cals = [response(x,r.sensitivity[i]) for x in [full,*np.array_split(full,2)]]
        for lo,hi in BANDS:
            f,a = cals[0]
            use = (f>=lo)&(f<=hi)
            delta = 20*np.log10(cals[1][1][use]/cals[2][1][use])
            checks.append([i,lo,np.median(delta),np.max(abs(delta)),np.min(a[use]),np.max(a[use])])
        for t,file in r.times[i]:
            name = file.split('/')[-1].split('.')[0]
            role = "target" if name in TEST else "control" if 7200<=t<86400 else "other"
            raw = low(r.read(file))
            for lo,hi in BANDS:
                y = pressure(raw,cals[0],lo,hi)[3*FS:-3*FS]
                if role=="target":
                    traces[(i,name,lo)] = y
                for dur in DURATIONS:
                    lev = db(windows(y,dur))
                    med,scale = robust(lev)
                    z = (lev-med)/scale
                    rows.append([i,name,role,lo,dur,t,t+3+np.argmax(z)/4,med,scale,max(lev),max(z)])
        print("converted",i,flush=True)
    df = pd.DataFrame(rows,columns="id file role low_Hz dur_s start_s peak_start_s median_dB mad_dB peak_dB peak_z".split())
    pd.DataFrame(checks,columns="id low_Hz half_bias_dB half_max_abs_dB min_uPa_per_count max_uPa_per_count".split()).to_csv(
        OUT/"calibration.csv",index=False,float_format="%.4f")
    df.to_csv(DATA/"all_levels.csv",index=False,float_format="%.6f")
    df[df.role!="control"].to_csv(OUT/"observed.csv",index=False,float_format="%.4f")
    return df,traces


def pulses(rng,kind,lo,dur,count):
    """Random-phase band noise or a deterministic frequency sweep with random phase."""
    n = FS*dur
    hi = dict(BANDS)[lo]
    t = np.arange(n)/FS
    if kind=="sweep":
        a,b = lo+2,hi-2
        phase = 2*np.pi*(a*t+(b-a)*t*t/(2*dur))
        v = np.sin(phase+rng.uniform(0,2*np.pi,(count,1)))
    else:
        f = rfftfreq(n,1/FS)
        coeff = rfft(rng.normal(size=(count,n)))
        coeff[:,(f<lo+1)|(f>hi-1)] = 0
        v = irfft(coeff,n=n)
    v *= np.hanning(n)
    return v/np.sqrt((v*v).mean(axis=1,keepdims=True))


def recover(rng, y, dur, lo, threshold, kind, trials):
    # Each trial selects a sample offset, a waveform, and an RMS level.
    # Re-estimate both median and MAD after insertion. A success must be
    # local to the injection and have a clean pre-injection comparison.
    n = dur*FS
    clean = windows(y,dur)
    m,s = robust(db(clean))
    base = (db(clean)-m)/s
    levels = np.arange(85,131,1)
    tally = np.zeros((2,len(levels)))
    margin = 2*n
    dropped = 0
    for _ in range(trials):
        position = int(rng.integers(margin,len(y)-margin-n))
        # Only windows with centre within +/- dur/2 of pulse centre.
        sel = slice((position-n//2+STRIDE-1)//STRIDE,(position+n//2)//STRIDE+1)
        if base[sel].max() >= min(threshold,6.):
            dropped += 1
            continue
        v = pulses(rng,kind,lo,dur,1)[0]
        # Use quadratic superposition on all overlapping windows only.
        begin = position//STRIDE - 4*dur
        z = y[begin*STRIDE:(begin+12*dur+1)*STRIDE]
        pad = np.zeros_like(z)
        j = position-begin*STRIDE
        pad[j:j+n] = v
        add = windows(pad,dur)
        cross = windows(z+pad,dur)-windows(z,dur)-add
        amps = 10**(levels[:,None]/20)
        raw = np.tile(clean,(len(levels),1))
        raw[:,begin:begin+len(add)] += amps*cross+(amps**2)*add
        lev = db(raw)
        cen = np.median(lev,axis=1)
        scale = 1.4826*np.median(abs(lev-cen[:,None]),axis=1)
        score = (lev[:,sel].max(axis=1)-cen)/scale
        tally += score[None,:] >= np.array([threshold,6.])[:,None]
    return levels,tally/(trials-dropped),dropped


def test_math():
    rng = np.random.default_rng(37)
    for dur in DURATIONS:
        y = rng.normal(size=FS*60)
        pulse = pulses(rng,"noise",5,dur,1)[0]
        assert abs(np.mean(pulse**2)-1)<1e-10
        pad = np.zeros_like(y)
        pad[2517:2517+len(pulse)] = pulse
        cross = windows(y+pad,dur)-windows(y,dur)-windows(pad,dur)
        np.testing.assert_allclose(windows(y+3*pad,dur),windows(y,dur)+3*cross+9*windows(pad,dur),atol=1e-10)
    # Known pressure spectral density in counts via an arbitrary flat gain.
    u = rng.normal(size=300*FS)*np.sqrt(FS/2)*24.
    f,g = response(u,-90)
    assert np.allclose(np.median(g[(f>5)&(f<60)]),1/24.,rtol=.03)


def main(trials):
    test_math()
    df,traces = baseline(Recordings())
    rng = np.random.default_rng(8032014)
    rows = []
    curves = []
    assert len(traces)==8
    for (i,name,lo),y in sorted(traces.items()):
        for dur in DURATIONS:
            subset = df[(df.id==i)&(df.low_Hz==lo)&(df.dur_s==dur)]
            ctl = subset[subset.role=='control'].peak_z.to_numpy()
            threshold = np.sort(ctl)[-3]
            event = subset[subset.file==name].iloc[0]
            for kind in ["noise","sweep"]:
                levels,fracs,dropped = recover(rng,y,dur,lo,threshold,kind,trials)
                def first(q,index=0):
                    frac = fracs[index]
                    ok = levels[np.minimum.accumulate(frac[::-1])[::-1]>=q]
                    return int(ok[0]) if len(ok) else np.nan
                rows.append([i,name,lo,dur,kind,len(ctl),threshold,event.peak_z,
                             np.sum(ctl>=event.peak_z),event.median_dB,trials,dropped,first(.5),first(.9),first(.95),first(.9,1),np.sum(ctl>=6)])
                curves.append(fracs[0])
                print(rows[-1],flush=True)
    res = pd.DataFrame(rows,columns=("id file low_Hz dur_s kind controls threshold_z observed_z "
                                    "control_ge_obs median_dB draws dropped dB50 dB90 dB95 z6_dB90 z6_control_ge").split())
    res.to_csv(OUT/"recovery.csv",index=False,float_format="%.5f")
    pd.DataFrame(np.asarray(curves).T,index=levels).to_csv(OUT/"curves.csv",index_label="dB",float_format="%.5f")


if __name__=="__main__":
    main(int(sys.argv[1]) if len(sys.argv)>1 else 2000)
