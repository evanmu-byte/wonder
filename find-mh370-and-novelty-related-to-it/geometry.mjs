// Pure geometry. No dependencies. Units km. Input from survey.py.
const {sin,cos,asin,log,sqrt,PI,abs,min,max,hypot,ceil,floor}=Math
const rad=PI/180, e=sqrt(0.0066943799901413165)
function q(p){
  const s=sin(p)
  return (1-e*e)*(s/(1-(e*s)**2)-log((1-e*s)/(1+e*s))/(2*e))
}
const qp=q(PI/2), R=6378.137*sqrt(qp/2)
function projection(lon=93,lat=-35){
  const b0=asin(q(lat*rad)/qp), d=6378.137*cos(lat*rad)/sqrt(1-(e*sin(lat*rad))**2)/(R*cos(b0))
  return ([x,y])=>{
    const b=asin(q(y*rad)/qp), l=(x-lon)*rad
    const k=R*sqrt(2/(1+sin(b0)*sin(b)+cos(b0)*cos(b)*cos(l)))
    return [k*d*cos(b)*sin(l),k/d*(cos(b0)*sin(b)-sin(b0)*cos(b)*cos(l))]
  }
}
const xy=projection()
function gc([x,y],[u,v]){
  return 12742.0176*asin(sqrt(sin((v-y)*rad/2)**2+cos(y*rad)*cos(v*rad)*sin((u-x)*rad/2)**2))
}
function sections(data,cut=5,offset=0,box=[88,100,-40,-30],maxGap=2.5,proj=xy){
  const [w,e,s,n]=box, result=[]
  for (const [name,record] of Object.entries(data)){
    const rows=Object.values(record)[0]
    for(let i=1;i<rows.length;i++){
      const [t,y,x]=rows[i-1], [z,v,u]=rows[i]
      if(!(w<x&&x<e&&w<u&&u<e&&s<y&&y<n&&s<v&&v<n))continue
      const a=Date.parse(t.replace(' ','T')), b=Date.parse(z.replace(' ','T')), h=(b-a)/3600000
      if(!(h>0&&h<=maxGap))continue
      const speed=gc([x,y],[u,v])/1.852/h
      if(speed>=cut)continue
      const day=new Date((a+b)/2+offset*3600000).toISOString().slice(0,10)
      const group=name.startsWith('sc')?'2018':
        day>='2025-03-25'&&day<='2025-03-28'?'M25':
        day>='2025-12-31'&&day<='2026-01-23'?'J26':day<'2025-03-25'?'early':'other'
      result.push({group,day,a:proj([x,y]),b:proj([u,v]),speed,trip:name,h})
    }
  }
  return result
}
function dist([x,y],[a,b],[u,v]){
  const dx=u-a,dy=v-b,den=dx*dx+dy*dy
  const f=den?max(0,min(1,((x-a)*dx+(y-b)*dy)/den)):0
  return sqrt((x-a-f*dx)**2+(y-b-f*dy)**2)
}
function polygons(data,proj=xy){
  return data.features.flatMap(f=>{
    const g=f.geometry
    if(f.properties.kind==='reported-unmapped'||g.type==='Point')return []
    return (g.type==='Polygon'?[g.coordinates]:g.coordinates).map(p=>p.map(r=>r.map(proj)))
  })
}
function signed(p,polys){
  let best=Infinity
  for(const poly of polys){
    let inside=false,d=Infinity
    for(const r of poly)for(let i=1;i<r.length;i++){
      const [x,y]=r[i-1],[u,v]=r[i]
      if((y>p[1])!==(v>p[1])&&p[0]<x+(p[1]-y)*(u-x)/(v-y))inside=!inside
      d=min(d,dist(p,r[i-1],r[i]))
    }
    best=min(best,inside?-d:d)
  }
  return best
}
// Scan horizontal lines. Intervals are packed [left,right,...] throughout.
function union(vals){
  if(vals.length<2)return vals.flat()
  vals.sort((a,b)=>a[0]-b[0])
  const out=[]
  for(const [x,y] of vals){
    if(!out.length||x>out[out.length-1])out.push(x,y)
    else if(y>out[out.length-1])out[out.length-1]=y
  }
  return out
}
function clip(a,b){
  const out=[]
  if(!a||!b)return out
  for(let i=0,j=0;i<a.length&&j<b.length;){
    const l=max(a[i],b[j]),r=min(a[i+1],b[j+1])
    if(l<r)out.push(l,r)
    if(a[i+1]<b[j+1])i+=2
    else j+=2
  }
  return out
}
function width(a){
  let v=0
  for(let i=0;i<a.length;i+=2)v+=a[i+1]-a[i]
  return v
}
function add(rows,j,item){
  if(!rows.has(j))rows.set(j,[])
  rows.get(j).push(item)
}
function finish(rows){
  for(const [j,ints] of rows)rows.set(j,union(ints))
  return rows
}
function fill(polys,h){
  const rows=new Map()
  for(const poly of polys){
    const crosses=new Map()
    for(const ring of poly)for(let k=1;k<ring.length;k++){
      let [x,y]=ring[k-1],[u,v]=ring[k]
      if(y>v){[x,u]=[u,x];[y,v]=[v,y]}
      if(y===v)continue
      const slope=(u-x)/(v-y)
      for(let j=ceil(y/h-.5);j<ceil(v/h-.5);j++)add(crosses,j,x+((j+.5)*h-y)*slope)
    }
    for(const [j,vals] of crosses){
      vals.sort((a,b)=>a-b)
      if(vals.length%2)throw Error('Open ring')
      for(let i=0;i<vals.length;i+=2)add(rows,j,[vals[i],vals[i+1]])
    }
  }
  return finish(rows)
}
// Capsule = convex hull of endpoint disks. For each y take the
// extrema of the two disk spans and both parallel sides.
function buffer(segs,r,h){
  const rows=new Map()
  for(const {a:[x,y],b:[u,v]} of segs){
    const dx=u-x,dy=v-y,len=hypot(dx,dy)
    const nx=len?-r*dy/len:0,ny=len?r*dx/len:0
    for(let j=ceil((min(y,v)-r)/h-.5);j<ceil((max(y,v)+r)/h-.5);j++){
      const z=(j+.5)*h
      let l=Infinity,t=-Infinity
      for(const [cx,cy] of [[x,y],[u,v]]){
        if(abs(cy-z)>r)continue
        const w=sqrt(max(0,r*r-(cy-z)**2))
        l=min(l,cx-w);t=max(t,cx+w)
      }
      if(dy)for(const s of [-1,1]){
        const f=(z-y-s*ny)/dy
        if(f>=0&&f<=1){
          const q=x+s*nx+f*dx
          l=min(l,q);t=max(t,q)
        }
      }
      if(t>l)add(rows,j,[l,t])
    }
  }
  return finish(rows)
}
function area(h,...masks){
  masks.sort((a,b)=>a.size-b.size)
  let sum=0
  for(const [j,row] of masks[0]){
    let a=row
    for(let k=1;k<masks.length&&a.length;k++)a=clip(a,masks[k].get(j))
    sum+=width(a)
  }
  return sum*h
}
function fit(segs,h,target=7571){
  let lo=0,hi=20
  for(let k=0;k<20;k++){
    const mid=(lo+hi)/2
    if(area(h,buffer(segs,mid,h))<target)lo=mid
    else hi=mid
  }
  if(hi===20)throw Error('radius out of range')
  return (lo+hi)/2
}
export {projection,xy,gc,sections,dist,polygons,signed,fill,clip,buffer,area,fit,width}
