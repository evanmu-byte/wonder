"""Offline-first survey audit. Python 3.10+. Distances in km and areas in km²."""
import csv
import hashlib
import json
from math import asin, atan2, cos, degrees, hypot, log, radians, sin, sqrt, pi, ceil, floor
from pathlib import Path
from urllib.request import urlopen

DATA, OUT = Path('data'), Path('results')
MAP = 'lilani-dk/mh370-open-search-map/'
OLD = MAP+'48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874/layers/'
NEW = MAP+'21332fff9d489c4958d5f2eee396028cc135aa17/layers/'
AIS = 'trise5631/trise5631.github.io/0cf564c21d5f48409df616e51f412057927ff7b3/'
GAPS, OI, SITES, ZONE, SHIP = ('atsb-2014-2017-gaps','oi-2018-coverage-traced',
                               'oi-2018-sites','oi-2025-zone','oi-2025-ship')

def prepare():
    DATA.mkdir(exist_ok=True)
    OUT.mkdir(exist_ok=True)
    for line in Path('SHA256SUMS').read_text().splitlines():
        sha, name = line.split()
        p = Path(name)
        prefix = AIS if p.suffix=='.js' else NEW if p.stem==SHIP else OLD
        if p.exists():
            raw = p.read_bytes()
        else:
            url = 'https://raw.githubusercontent.com/'+prefix+p.name
            with urlopen(url,timeout=40) as response:
                raw = response.read(2000000)
        if hashlib.sha256(raw).hexdigest()!=sha:
            raise ValueError('Unexpected content: '+name)
        if not p.exists():
            p.write_bytes(raw)

def table(name, rows):
    rows=list(rows)
    with (OUT/(name+'.csv')).open('w',newline='') as out:
        w=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k:round(v,7) if type(v)==float else v for k,v in row.items()})

# Ellipsoidal Lambert azimuthal equal area, WGS84, Snyder eqs 24-17ff.
E=sqrt(0.0066943799901413165)
def q(phi):
    u=sin(phi)
    return (1-E*E)*(u/(1-(E*u)**2)-log((1-E*u)/(1+E*u))/(2*E))
QP=q(pi/2)
R=6378.137*sqrt(QP/2)
def projection(lon0=93,lat0=-35):
    phi=radians(lat0)
    b0=asin(q(phi)/QP)
    d=6378.137*cos(phi)/sqrt(1-(E*sin(phi))**2)/(R*cos(b0))
    def xy(lon,lat):
        b=asin(q(radians(lat))/QP)
        l=radians(lon-lon0)
        k=R*sqrt(2/(1+sin(b0)*sin(b)+cos(b0)*cos(b)*cos(l)))
        return k*d*cos(b)*sin(l),k/d*(cos(b0)*sin(b)-sin(b0)*cos(b)*cos(l))
    return xy
xy=projection()

def features(name):
    return json.loads((DATA/(name+'.geojson')).read_bytes())['features']

def polygons(name,proj=xy,limit=None):
    for f in features(name)[:limit]:
        g=f['geometry']
        assert g['type'] in ('Polygon','MultiPolygon')
        for p in ([g['coordinates']] if g['type']=='Polygon' else g['coordinates']):
            yield [[proj(*pt) for pt in ring] for ring in p]

def area(poly):
    def ringarea(r):
        assert r[0]==r[-1]
        return abs(sum(x*v-y*u for (x,y),(u,v) in zip(r,r[1:])))/2
    return ringarea(poly[0])-sum(map(ringarea,poly[1:]))

def union(intervals):
    out=[]
    for l,r in sorted(intervals):
        if not out or l>out[-1][1]:
            out.append((l,r))
        elif r>out[-1][1]:
            out[-1]=(out[-1][0],r)
    return out

def intersect(a,b):
    i=j=0
    while i<len(a) and j<len(b):
        l=max(a[i][0],b[j][0])
        r=min(a[i][1],b[j][1])
        if l<r: yield l,r
        if a[i][1]<b[j][1]: i+=1
        else: j+=1

def length(a):
    return sum(r-l for l,r in a)

def lines(polys,h):
    # Centre-of-strip quadrature, exact horizontal spans. Parity within
    # polygons, set union between polygons. Lower end included, upper excluded.
    rows={}
    for p in polys:
        crossings={}
        for ring in p:
            for a,b in zip(ring,ring[1:]):
                (x,y),(u,v)=(a,b) if a[1]<b[1] else (b,a)
                if v==y: continue
                slope=(u-x)/(v-y)
                for j in range(ceil(y/h-.5),ceil(v/h-.5)):
                    crossings.setdefault(j,[]).append(x+((j+.5)*h-y)*slope)
        for j,xs in crossings.items():
            xs.sort()
            assert len(xs)%2==0
            rows.setdefault(j,[]).extend(zip(xs[::2],xs[1::2]))
    return {j:union(v) for j,v in rows.items()}

def disks(points,r,h):
    rows={}
    for x,y in points:
        for j in range(ceil((y-r)/h-.5),ceil((y+r)/h-.5)):
            dx=sqrt(max(0,r*r-((j+.5)*h-y)**2))
            rows.setdefault(j,[]).append((x-dx,x+dx))
    return {j:union(v) for j,v in rows.items()}

def size(rows,h):
    return h*sum(map(length,rows.values()))

def common(a,b):
    if len(a)>len(b): a,b=b,a
    return {j:list(intersect(v,b[j])) for j,v in a.items() if j in b}

def tracks():
    for path in sorted(DATA.glob('*.js')):
        # Parse only the JSON object. Never evaluate JS.
        s=path.read_text()
        assert s.startswith('parse(')
        obj,_=json.JSONDecoder().raw_decode(s[6:])
        ship,=obj['data']
        for row in obj['data'][ship]:
            t,lat,lon=row[:3]
            speed=row[4] if len(row)>4 and isinstance(row[4],(int,float)) else None
            yield path.stem,t,lon,lat,speed

def period(day):
    if '2025-03-25'<=day<='2025-03-28': return 'M25'
    if '2025-12-31'<=day<='2026-01-23': return 'J26'
    if day<'2025-03-25': return 'early'
    return 'other'

def armada(cut=5,offset=0):
    from datetime import datetime,timedelta
    for trip,t,lon,lat,v in tracks():
        if trip.startswith('sc') or not (88<=lon<=100 and -40<=lat<=-30): continue
        day=str((datetime.fromisoformat(t[:16])+timedelta(hours=offset)).date())
        if v is not None and v<cut:
            yield period(day),t,xy(lon,lat)

if __name__=='__main__':
    prepare()
