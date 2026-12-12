import {gc,projection,dist,sections} from './geometry.mjs'
import {data,save} from './loader.mjs'
async function vbd(){
  const url='https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/21332fff9d489c4958d5f2eee396028cc135aa17/layers/vbd-search-ships.geojson'
  const res=await fetch(url)
  if(!res.ok)throw Error(res.status)
  return res.json()
}
function decode(f){
  const id=f.properties.vbd_id
  const match=id.match(/_d(\d{4})(\d\d)(\d\d)_t(\d\d)(\d\d)(\d\d)(\d)_x(\d+)E_y(\d+)S_/)
  if(!match)throw Error('Unsupported ID')
  const [,Y,M,D,h,m,s,t,X,Z]=match
  const time=Date.UTC(+Y,+M-1,+D,+h,+m,+s,100*t),p=[X/10000,-Z/10000]
  if(gc(p,f.geometry.coordinates)>.1||Math.abs(Date.parse(f.properties.seen_utc.replace(' ','T')+'Z')-time)>=60000)throw Error('unexpected rounding')
  return {id,time,p,cluster:f.properties.in_lone_cluster}
}
function voyage(name){
  const rows=Object.values(data.tracks[name])[0].map(([t,y,x])=>({t:Date.parse(t.replace(' ','T')),p:[x,y]}))
  if(!rows.every((r,i)=>i===0||r.t-rows[i-1].t===3600000))throw Error('hourly series required')
  return rows
}
function bracket(rows,t){
  const i=Math.floor((t-rows[0].t)/3600000)
  if(!(i>=0&&i+1<rows.length))throw Error('outside phase')
  return [rows[i],rows[i+1]]
}
function interpolate(a,b,t){
  const f=(t-a.t)/(b.t-a.t)
  return a.p.map((x,j)=>x+f*(b.p[j]-x))
}
function residualKm(rows,t,p){
  const [a,b]=bracket(rows,t)
  return gc(p,interpolate(a,b,t))
}
function inspect(d,rows){
  const {p,time}=d, [a,b]=bracket(rows,time)
  const km=gc(p,interpolate(a,b,time))
  const endpoints=[a,b].map(v=>gc(v.p,p))
  const proj=projection(...p),origin=proj(p),coords=rows.map(v=>proj(v.p))
  const all=coords.slice(1).map((q,i)=>dist(origin,coords[i],q))
  const closest=Math.min(...all),nearestStart=new Date(rows[all.indexOf(closest)].t).toISOString()
  const stress=[]
  for(const slack of [0,2,5,10]){
    // Allow slack km in combined position and light error at each endpoint.
    const required=Math.max(0,...[a,b].map((v,i)=>(endpoints[i]-slack)*3600000/Math.abs(v.t-time)/1.852))
    const mean=Math.max(0,endpoints[0]+endpoints[1]-2*slack)/1.852
    stress.push({slack,required,mean})
  }
  const shifts=[]
  for(const hours of [1,6,12,24,48]){
    const vals=[]
    for(let k=-hours*60;k<=hours*60;k++)vals.push(residualKm(rows,time+k*60000,p))
    shifts.push({hours,minKm:Math.min(...vals)})
  }
  const omit=[]
  for(const [i,j] of [[-1,0],[0,1],[-1,1],[-2,2],[-3,3]]){
    const l=rows[rows.indexOf(a)+i],r=rows[rows.indexOf(b)+j]
    omit.push({i,j,km:gc(p,interpolate(l,r,time))})
  }
  return {id:d.id,utc:new Date(time).toISOString(),cluster:d.cluster,km,endpoints,
    hourlyStep:gc(a.p,b.p),closest,nearestStart,stress,shifts,omit}
}
const day=86400000
function permutations(a){
  if(!a.length)return [[]]
  return a.flatMap((x,i)=>permutations(a.filter((_,j)=>i!==j)).map(b=>[x,...b]))
}
function controls(cluster,rows){
  const days=cluster.map(d=>Math.floor(d.time/day))
  const matrix=cluster.map(d=>days.map(k=>residualKm(rows,k*day+d.time%day,d.p)))
  const orders=permutations(days.map((d,i)=>i))
  const metrics=[]
  for(const threshold of [.5,1,2,5,10]){
    const counts=orders.map(order=>order.filter((k,i)=>matrix[i][k]<=threshold).length)
    const hist=Array.from({length:6},(_,i)=>counts.filter(v=>v===i).length)
    metrics.push({threshold,observed:counts[0],hist,asMany:counts.filter(c=>c>=counts[0]).length})
  }
  const rotations=[]
  for(let shift=0;shift<24;shift++){
    const values=cluster.map(d=>{
      const j=Math.floor((d.time-Date.UTC(2025,11,31))/day)
      const time=Date.UTC(2025,11,31)+((j+shift)%24)*day+d.time%day
      return residualKm(rows,time,d.p)
    })
    rotations.push({shift,within1:values.filter(k=>k<=1).length,median:values.sort((a,b)=>a-b)[2]})
  }
  return {matrix,metrics,rotations}
}
function lights(source){
  const dots=source.features.filter(f=>f.properties.kind==='vbd-light').map(decode)
  const march=voyage('phase2.js'),winter=voyage('phase3.js')
  const rows=dots.map(d=>inspect(d,d.time<Date.UTC(2025,11,1)?march:winter))
  const tests=controls(dots.filter(d=>d.cluster),winter)
  return JSON.parse(JSON.stringify({rows,tests},(k,v)=>typeof v==='number'?+v.toFixed(6):v))
}
async function run(){save('lights',lights(await vbd()))}
run()
