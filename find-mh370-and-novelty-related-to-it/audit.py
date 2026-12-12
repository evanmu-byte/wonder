"""Measure calendar leakage in a ship-position proxy. No inference of sonar absence."""
from survey import *
from collections import Counter

def points(cut=5,offset=0):
    obs=list(armada(cut,offset))
    return {k:[p for a,t,p in obs if a in ids] for k,ids in
            [('all',{'M25','J26','early','other'}),('contract',{'M25','J26'}),
             ('early',{'early'}),('other',{'other'}),('march',{'M25'}),('winter',{'J26'})]}

def match(pts,h=.05,target=7571):
    lo,hi=0.,12.
    if size(disks(pts,hi,h),h)<target: raise ValueError('radius bracket')
    for _ in range(22):
        mid=(lo+hi)/2
        if size(disks(pts,mid,h),h)<target: lo=mid
        else: hi=mid
    return (lo+hi)/2

def compare(mask,ref,h):
    m=size(mask,h)
    r=size(ref,h)
    joint=size(common(mask,ref),h)
    return dict(km2=m,shared=joint,proxy_only=r-joint,model_only=m-joint,
                jaccard=joint/(m+r-joint))

def calendar(h):
    ref=lines(polygons(SHIP,limit=1),h)
    pts=points()
    c=disks(pts['contract'],2.5,h)
    allmask=disks(pts['all'],2.5,h)
    for key,ps in pts.items():
        mask=disks(ps,2.5,h)
        yield dict(h=h,group=key,n=len(ps),**compare(mask,ref,h),
                   inside_all=size(common(mask,allmask),h),
                   inside_contract=size(common(mask,c),h))

def robustness():
    h=.04
    ref=lines(polygons(SHIP,limit=1),h)
    for cut in (3,4,5,6,8):
        for offset in (-6,0,6,8,12):
            pts=points(cut,offset)
            for key in ('all','contract'):
                if offset and key=='all': continue
                ps=pts[key]
                r=match(ps,h)
                yield dict(speed_lt=cut,hours_added=offset,group=key,n=len(ps),
                    fixed_km2=size(disks(ps,2.5,h),h),radius=r,
                    **compare(disks(ps,r,h),ref,h))

def overlap(h,r):
    # Only shaded 2018 polygons. Fifth feature is explicitly unmapped.
    oi=lines(polygons(OI,limit=4),h)
    sites=lines(polygons(SITES),h)
    zone=lines(polygons(ZONE),h)
    ref=lines(polygons(SHIP,limit=1),h)
    pts=points()
    fitted=disks(pts['contract'],r,h)
    fixed=disks(pts['contract'],2.5,h)
    early=disks(pts['early'],2.5,h)
    native=list(polygons(GAPS,lambda x,y:(x,y)))
    for i,p in enumerate(polygons(GAPS)):
        gap=lines([p],h)
        lons,lats=zip(*native[i][0])
        def s(m): return size(common(gap,m),h)
        yield dict(id=i+1,west=min(lons),south=min(lats),east=max(lons),north=max(lats),
                   shoelace=area(p),strips=size(gap,h),shaded=s(oi),box=s(sites),zone=s(zone),
                   published=s(ref),early=s(early),fixed=s(fixed),fit=s(fitted),
                   published_outside=s(ref)-s(common(ref,oi)),
                   fit_outside=s(fitted)-s(common(fitted,oi)))

def main():
    prepare()
    cal=[r for h in (.05,.02,.01,.005) for r in calendar(h)]
    table('calendar',cal)
    robustness_rows=list(robustness())
    table('sensitivity',robustness_rows)
    r=match(points()['contract'],.01)
    print('Post-signing 7571 radius',r,flush=True)
    totals=[]
    for h in (.05,.02,.01,.005,.002):
        rows=list(overlap(h,r))
        totals.append(dict(h=h,**{k:sum(x[k] for x in rows) for k in list(rows[0])[5:]}))
        print(totals[-1],flush=True)
    table('convergence',totals)
    table('gaps',rows)

if __name__=='__main__':
    main()
