import {experiment} from './control.mjs'
import {save} from './loader.mjs'

// Test speed information conditional on the day and ship route.
// One location per hour to remove mechanical length advantage.
// Offset k moves all speed labels on a UTC day by k hours.
function dayBlocks(base,cut,frac){
  const d=new Map()
  for(const s of base){
    if(!d.has(s.day))d.set(s.day,[])
    d.get(s.day).push(s)
  }
  const days=[]
  for(const [day,rows] of d){
    if(rows.length!==24||rows.some(s=>s.h!==1))continue
    const slow=rows.map(s=>s.speed<cut)
    if(slow.every(Boolean)||slow.every(v=>!v))continue
    const block=rows.map(({a,b},i)=>{
      let bits=0
      for(let k=0;k<24;k++)if(slow[(i+k)%24])bits|=1<<k
      return {x:a[0]+(b[0]-a[0])*frac,y:a[1]+(b[1]-a[1])*frac,bits,day:days.length}
    })
    days.push(block)
  }
  return days
}
function rotations(days,n,seed){
  let state=seed>>>0
  function rand(){
    state^=state<<13;state^=state>>>17;state^=state<<5
    return (state>>>0)/4294967296
  }
  const draws=new Uint32Array(n*days.length)
  for(let i=0;i<draws.length;i++)draws[i]=i<days.length?1:1<<Math.floor(rand()*24)
  return draws
}
function coverage(mask,h,days,draws,radii){
  const count=draws.length/days.length,D=days.length
  const hits=radii.map(()=>new Uint32Array(count))
  const all=radii.map(()=>0)
  const pts=days.flat(),rmax=Math.max(...radii)
  const local=new Map()
  // Use a joint 24-bit mask for all reachable hourly positions
  // of one day. Compress identical sets of reachable offsets.
  let total=0
  for(const [j,xs] of mask){
    const y=(j+.5)*h
    const near=pts.filter(p=>Math.abs(p.y-y)<=rmax)
    for(let k=0;k<xs.length;k+=2){
      const match=near.filter(p=>p.x>=xs[k]-rmax&&p.x<=xs[k+1]+rmax)
      for(let i=Math.ceil(xs[k]/h-.5);i<Math.ceil(xs[k+1]/h-.5);i++){
        const x=(i+.5)*h
        total++
        const codes=radii.map(()=>new Map())
        for(const p of match){
          const v=(x-p.x)**2+(y-p.y)**2
          if(v>rmax*rmax)continue
          for(let r=0;r<radii.length;r++)if(v<=radii[r]**2){
            const c=codes[r]
            c.set(p.day,(c.get(p.day)||0)|p.bits)
          }
        }
        for(let r=0;r<radii.length;r++){
          if(!codes[r].size)continue
          all[r]++
          const flat=[...codes[r]].flat(),key=r+':'+flat.join(',')
          const item=local.get(key)
          if(item)item.cells++
          else local.set(key,{flat,cells:1,r})
        }
      }
    }
  }
  for(const {flat,cells,r} of local.values()){
    const hist=hits[r]
    for(let i=0;i<count;i++)for(let k=0;k<flat.length;k+=2){
      if(draws[i*D+flat[k]]&flat[k+1]){
        hist[i]+=cells
        break
      }
    }
  }
  return {total,hits,all}
}
function trial(site,h=.5,guard=3,outer=20,cut=5,frac=.5,n=2000){
  const {base,core,ring}=experiment(site,h,guard,outer,true)
  const days=dayBlocks(base,cut,frac)
  const radii=[2.5,5,10,15,20]
  const draws=rotations(days,n,120626)
  const c=coverage(core,h,days,draws,radii),b=coverage(ring,h,days,draws,radii)
  return radii.map((r,i)=>{
    const scores=Array.from(c.hits[i],(v,j)=>v/c.total-b.hits[i][j]/b.total)
    return {site,h,guard,outer,cut,frac,r,days:days.length,
      slowHours:days.flat().filter(p=>p.bits&1).length,coreArea:c.total*h*h,ringArea:b.total*h*h,
      coreRate:c.hits[i][0]/c.total,ringRate:b.hits[i][0]/b.total,
      allRate:c.all[i]/c.total-b.all[i]/b.total,scores}
  })
}
function summary(rows){
  const result=[]
  const rowset=rows.slice()
  for(const r of rows.filter(s=>s.site===1)){
    const arr=rows.filter(s=>s.r===r.r)
    if(arr.length!==4)throw Error('need four sites')
    const mean=k=>arr.reduce((s,t)=>s+t[k],0)/4
    rowset.push({...r,site:0,coreArea:undefined,ringArea:undefined,
      coreRate:mean('coreRate'),ringRate:mean('ringRate'),allRate:mean('allRate'),
      scores:r.scores.map((_,i)=>arr.reduce((s,t)=>s+t.scores[i],0)/4)})
  }
  for(const {scores,...meta} of rowset){
    const n=scores.length-1,actual=scores[0]
    const sorted=scores.slice(1).sort((a,b)=>a-b)
    const mean=sorted.reduce((s,v)=>s+v,0)/n
    const low=sorted[Math.floor(n*.025)],high=sorted[Math.floor(n*.975)]
    const atLeast=sorted.filter(v=>v>=actual).length
    result.push({...meta,n,actual,mean,low,high,delta:actual-mean,atLeast})
  }
  return JSON.parse(JSON.stringify(result,(k,v)=>typeof v==='number'?+v.toFixed(7):v))
}
function scenario(h,guard,outer,cut,frac,n){
  return summary([1,2,3,4].flatMap(site=>trial(site,h,guard,outer,cut,frac,n)))
}
const configs=[[.5,3,20,5,.5],[.25,3,20,5,.5],[.5,3,20,5,0],[.5,3,20,5,1],
  [.5,3,20,3,.5],[.5,3,20,8,.5],[.5,1,20,5,.5],[.5,5,20,5,.5],
  [.5,3,10,5,.5],[.5,3,40,5,.5]]
function run(){save('timing',configs.flatMap(c=>scenario(...c,10000)))}
export {dayBlocks,rotations,coverage,configs}
if(import.meta.url===new URL('file:'+process.argv[1]).href)run()
