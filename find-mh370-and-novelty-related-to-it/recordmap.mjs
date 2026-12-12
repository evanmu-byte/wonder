import {writeFileSync} from 'node:fs'
import {earlier,residual} from './residual.mjs'
import {snapshot} from './december.mjs'
import {inverse} from './witness.mjs'
import {dist} from './geometry.mjs'

// Polygonise centre-sampled square cells. Trace with material on
// the left and take the left turn at a diagonal contact.
function contours(mask,h){
  const graph=new Map(),cells=[]
  function edge(a,b){
    const u=a.join(','),v=b.join(',')
    if(graph.get(v)?.has(u)){
      const reverse=graph.get(v)
      reverse.delete(u)
      if(!reverse.size)graph.delete(v)
    }else{
      if(!graph.has(u))graph.set(u,new Set())
      graph.get(u).add(v)
    }
  }
  for(const [j,xs] of mask){
    for(let k=0;k<xs.length;k+=2){
      for(let i=Math.ceil(xs[k]/h-.5);i<Math.ceil(xs[k+1]/h-.5);i++){
        cells.push([(i+.5)*h,(j+.5)*h])
        const a=[i,j],b=[i+1,j],c=[i+1,j+1],d=[i,j+1]
        edge(a,b);edge(b,c);edge(c,d);edge(d,a)
      }
    }
  }
  const parse=s=>s.split(',').map(Number)
  const loops=[]
  while(graph.size){
    const first=graph.keys().next().value
    let u=first,last=null
    const ring=[]
    do{
      const [x,y]=parse(u)
      const adj=graph.get(u)
      if(!adj?.size)throw Error('open chain')
      const turn=v=>{
        const [a,b]=parse(v)
        return last?(x-last[0])*(b-y)-(y-last[1])*(a-x):0
      }
      const next=[...adj].sort((a,b)=>turn(b)-turn(a))[0]
      adj.delete(next)
      if(!adj.size)graph.delete(u)
      last=[x,y];ring.push(last);u=next
    }while(u!==first)
    const area=ring.reduce((v,[x,y],i)=>{
      const [a,b]=ring[(i+1)%ring.length]
      return v+x*b-y*a
    },0)/2
    if(area<=0||new Set(ring.map(p=>p.join(','))).size!==ring.length)throw Error('inspect holes or self contacts')
    ring.push(ring[0])
    loops.push({ring,area})
  }
  if(loops.reduce((s,r)=>s+r.area,0)!==cells.length)throw Error('cell count mismatch')
  return {loops,cells}
}
function recordmap(old,dec,h=.025){
  const features=[]
  residual(old,dec,1,h,(mask,proj,x,y,lines)=>{
    const {loops,cells}=contours(mask,h)
    const dates=new Set()
    for(const p of cells)for(const s of lines)if(dist(p,s.a,s.b)<=2.5)dates.add(s.day)
    for(const {area,ring} of loops){
      const coords=ring.map(([i,j])=>inverse([i*h,j*h],proj,x,y).map(a=>+a.toFixed(7)))
      features.push({type:'Feature',properties:{gap:1,cell_m:h*1000,
        cell_area_km2:+(area*h*h).toFixed(7),all_parts_days:[...dates].sort().join(','),
        purpose:'Mission record lookup only. No detection or coverage inference.',
        credit:'Lilani CC BY 4.0 and source governments, MH370-CAPTION. See RECORDS.md.'},
        geometry:{type:'Polygon',coordinates:[coords]}})
    }
  })
  return {type:'FeatureCollection',features}
}
async function run(){
  writeFileSync('results/records.geojson',JSON.stringify(recordmap(await earlier(),await snapshot()))+'\n')
}
run()
