import {projection,polygons,signed} from './geometry.mjs'
import {data,save} from './loader.mjs'
import {snapshot} from './december.mjs'

// Apply one common offset to all reports. No pointwise resampling.
// Preserve the clustering and revisit structure of the ship trajectory.
function offsets(source,N=720){
  const proj=projection(91.05,-35.66)
  const gaps=polygons(data.gaps,proj),shade=polygons(data.shade,proj)
  const obs=source.positions.filter(p=>p.utc>='2026-12-06'&&p.utc<'2026-12-12')
    .map(p=>({p:proj([p.lon,p.lat]),utc:p.utc,day:1<<(Number(p.utc.slice(8,10))-6)}))
  const base=[]
  const candidates=gaps.map((poly,i)=>{
    const xx=poly[0].map(p=>p[0]),yy=poly[0].map(p=>p[1])
    const x0=Math.min(...xx),x1=Math.max(...xx),y0=Math.min(...yy),y1=Math.max(...yy)
    const points=obs.filter(({p:[x,y]})=>x>=x0-30&&x<=x1+30&&y>=y0-30&&y<=y1+30)
    for(const {utc,p} of points){
      const d=signed(p,[poly])
      if(d<=0)base.push({id:i+1,utc,inside_km:-d,shade_km:signed(p,shade)})
    }
    return {id:i+1,poly,x0,x1,y0,y1,points}
  }).filter(g=>g.points.length)
  function trial(dx,dy){
    let count24=0,days24=0,peak=0,multi=false,both=false,distinct=0
    for(const {id,poly,x0,x1,y0,y1,points} of candidates){
      let n=0,days=0
      for(const {day,p} of points){
        const x=p[0]+dx,y=p[1]+dy
        if(x<x0||x>x1||y<y0||y>y1)continue
        if(signed([x,y],[poly])<=0){n++;days|=day}
      }
      const repeat=!!(days&(days-1))
      if(id===24){count24=n;days24=+repeat}
      peak=Math.max(peak,n)
      if(n)distinct++
      if(repeat)multi=true
      if(repeat&&n>=5)both=true
    }
    return {count24,days24,peak,multi,both,distinct}
  }
  const tests=[]
  for(const r of [.05,.1,.15,.2,.25,.3,.4,.45,.5,.75,1,1.5,2,3,4,5,7,10,15,20,25,30]){
    let any24=0,revisit24=0,peak5=0,revisitAny=0,joint=0,lo=Infinity,hi=0
    for(let k=0;k<N;k++){
      const t=2*Math.PI*k/N
      const {count24,days24,peak,multi,both}=trial(r*Math.cos(t),r*Math.sin(t))
      any24+=+(count24>0);revisit24+=days24;peak5+=+(peak>=5)
      revisitAny+=+multi;joint+=+both
      lo=Math.min(lo,count24);hi=Math.max(hi,count24)
    }
    tests.push({r,N,any24,revisit24,peak5,revisitAny,joint,lo,hi})
  }
  return {base,original:trial(0,0),tests}
}
async function run(){save('offsets',offsets(await snapshot(),3600))}
run()
