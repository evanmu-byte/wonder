import {sections,dist,polygons,signed,xy} from './geometry.mjs'
import {data,save} from './loader.mjs'

// Compute the distance of the closed set of segments to a polygon.
// Includes segment crossings and endpoints inside. No grid or buffer.
function cross([x,y],[u,v],[a,b]){return (u-x)*(b-y)-(v-y)*(a-x)}
function segmentDistance(a,b,u,v){
  if(cross(a,b,u)*cross(a,b,v)<0&&cross(u,v,a)*cross(u,v,b)<0)return 0
  return Math.min(dist(a,u,v),dist(b,u,v),dist(u,a,b),dist(v,a,b))
}
function nearest(poly,segs){
  let best=Infinity,when=null
  const pts=poly[0], c=pts[0]
  const radius=Math.max(...pts.map(p=>dist(p,c,c)))
  for(const s of segs){
    const {a,b}=s
    if(dist(c,a,b)>best+radius)continue
    if(signed(a,[poly])<=0)return {distance:0,day:s.day}
    for(const r of poly)for(let j=1;j<r.length;j++){
      const d=segmentDistance(a,b,r[j-1],r[j])
      if(d<best){best=d;when=s.day}
    }
  }
  return {distance:+best.toFixed(5),day:when}
}
function boundaryTests(){
  const gaps=polygons(data.gaps),rows=[]
  for(const cut of [3,5,8,12,100])for(const offset of [-12,0,8,12]){
    const segs=sections(data.tracks,cut,offset,[80,110,-43,-22],2.5)
    for(const group of ['contract','early']){
      const subset=segs.filter(s=>group==='contract'?['M25','J26'].includes(s.group):s.group===group)
      const distances=gaps.map((p,i)=>({id:i+1,...nearest(p,subset)}))
      const closest=distances.slice().sort((a,b)=>a.distance-b.distance)[0]
      rows.push({cut,offset,group,n:subset.length,closest,distances})
    }
  }
  return rows
}
function run(){save('bounds',boundaryTests())}
export {nearest}
if(import.meta.url===new URL('file:'+process.argv[1]).href)run()
