import {projection,sections,polygons,fill,clip,buffer,area,width,dist} from './geometry.mjs'
import {data,save} from './loader.mjs'

function minus(a,b){
  if(!b||!b.length)return a
  const out=[]
  for(let i=0;i<a.length;i+=2){
    let x=a[i],u=a[i+1]
    for(let j=0;j<b.length&&x<u;j+=2){
      if(b[j+1]<=x)continue
      if(b[j]>=u)break
      if(x<b[j])out.push(x,b[j])
      x=Math.max(x,b[j+1])
    }
    if(x<u)out.push(x,u)
  }
  return out
}
function difference(a,...others){
  const out=new Map()
  for(const [i,row] of a){
    let part=row
    for(const m of others)part=minus(part,m.get(i))
    if(part.length)out.set(i,part)
  }
  return out
}
function boundary(polys){
  return polys.flatMap(p=>p.flatMap(r=>r.slice(1).map((b,i)=>({a:r[i],b}))))
}
const origins=[[93.7,-34.3],[96.4,-32],[98.1,-30],[100,-27.6]]
const radii=[.5,1,1.5,2,2.5,3,4,4.807425,5,6,7,8,9,10,12,15,17,20,25,30,40,45]
function experiment(site,h=.1,guard=3,outer=20,raw=false){
  const proj=projection(...origins[site-1])
  const all=polygons(data.shade,proj)
  const local=[all[site-1]]
  const shade=fill(local,h)
  const edges=boundary(local)
  const unc=buffer(edges,guard,h)
  const core=difference(shade,unc)
  // Control ring excludes other shading, its uncertain edges and
  // the explicitly unmapped north extension (also buffered).
  const untraced=data.shade.features.filter(f=>f.properties.kind==='reported-unmapped')
    .map(f=>({...f,properties:{}}))
  const other=all.filter((_,i)=>i!==site-1).concat(polygons({features:untraced},proj))
  const ring=difference(buffer(edges,outer,h),shade,unc,fill(other,h),buffer(boundary(other),guard,h))
  const base=sections(data.tracks,100,0,[85,106,-40,-23],2.5,proj)
    .filter(s=>s.group==='2018'&&s.day>='2018-01-22'&&s.day<='2018-05-27')
  if(raw)return {core,ring,base}
  const centre=[0,0],reach=Math.max(...local[0][0].map(p=>dist(p,centre,centre)))+outer
  const a=area(h,shade),c=area(h,core),n=area(h,ring)
  function test(cut=5,rads=radii,mode='slow'){
    let lines=base.filter(s=>mode==='fast'?s.speed>=cut:s.speed<cut)
    if(mode==='points')lines=lines.flatMap(s=>[{a:s.a,b:s.a},{a:s.b,b:s.b}])
    if(mode==='single')lines=lines.filter(s=>s.h===1)
    return rads.map(r=>{
      const near=lines.filter(s=>dist(centre,s.a,s.b)<=reach+r)
      const m=buffer(near,r,h)
      const hit=area(h,core,m)/c,spill=area(h,ring,m)/n
      return {site,h,guard,outer,cut,mode,r,shaded:a,core:c,ring:n,
        shadedHit:area(h,shade,m)/a,coreHit:hit,ringHit:spill,youden:hit-spill}
    })
  }
  return test
}
function rounded(rows){return JSON.parse(JSON.stringify(rows,(k,v)=>typeof v==='number'?+v.toFixed(7):v))}
function panel(site,h,guard,outer,full=true){
  const test=experiment(site,h,guard,outer)
  let rows=test(5)
  if(full){
    for(const cut of [2,3,4,6,8,12,100])rows.push(...test(cut))
    for(const mode of ['points','single','fast'])rows.push(...test(5,radii,mode))
  }
  return rounded(rows)
}
function run(){
  const [site,h,guard,outer,full]=process.argv.slice(2).map(Number)
  if(!origins[site-1]||!h||!guard||outer<=guard)throw Error('site h guard outer full')
  save('site-'+[site,h,guard,outer,full].join('-'),panel(site,h,guard,outer,!!full))
}
export {difference,boundary,experiment}
if(import.meta.url===new URL('file:'+process.argv[1]).href)run()
