import {experiment} from './control.mjs'
import {dayBlocks,rotations,coverage,configs} from './timing.mjs'
import {save} from './loader.mjs'

// Compare precision on the core + outer ring, before and after
// matching the total predicted area separately within each site.
function comparePrecision(site,h,guard,outer,cut,frac,n,step=.5){
  const {base,core,ring}=experiment(site,h,guard,outer,true)
  const days=dayBlocks(base,cut,frac),draws=rotations(days,n,120626)
  const radii=Array.from({length:Math.round(24/step)},(_,i)=>(i+1)*step)
  const c=coverage(core,h,days,draws,radii),b=coverage(ring,h,days,draws,radii)
  const total=(i,j)=>i<0?0:c.hits[i][j]+b.hits[i][j]
  return [2.5,5,10,15,20].map(r=>{
    const k=radii.indexOf(r),target=total(k,0)
    if(k<0||!target)throw Error('target missing')
    const raw=[],matched=[],ratios=[]
    for(let j=0;j<n;j++){
      const count=total(k,j)
      raw.push(count?c.hits[k][j]/count:null)
      ratios.push(count/target)
      let i=0
      while(i<radii.length&&total(i,j)<target)i++
      if(i===radii.length){matched.push(null);continue}
      const start=total(i-1,j),share=(target-start)/(total(i,j)-start)
      const prev=i?c.hits[i-1][j]:0
      matched.push((prev+share*(c.hits[i][j]-prev))/target)
    }
    if(Math.abs(raw[0]-matched[0])>1e-10)throw Error('unmatched baseline')
    return {site,h,guard,outer,cut,frac,r,step,predictedKm2:target*h*h,
      coreFraction:c.total/(c.total+b.total),raw,matched,ratios}
  })
}
function describe(arr){
  const actual=arr[0],rest=arr.slice(1).filter(x=>x!==null).sort((x,y)=>x-y)
  const n=rest.length,mean=rest.reduce((s,x)=>s+x,0)/n
  return {actual,n,mean,low:rest[Math.floor(n*.025)],high:rest[Math.floor(n*.975)],
    delta:actual-mean,atLeast:rest.filter(v=>v>=actual).length}
}
function precisionRun(h,guard,outer,cut,frac,n,step=.5){
  const output=[]
  const rows=[1,2,3,4].flatMap(site=>comparePrecision(site,h,guard,outer,cut,frac,n,step))
  for(const first of rows.filter(t=>t.site===1)){
    const subset=rows.filter(t=>t.r===first.r)
    function avg(key){
      return first[key].map((v,j)=>subset.some(x=>x[key][j]===null)?null:
        subset.reduce((s,x)=>s+x[key][j],0)/4)
    }
    rows.push({...first,site:0,predictedKm2:undefined,coreFraction:undefined,
      raw:avg('raw'),matched:avg('matched'),ratios:avg('ratios')})
  }
  for(const {raw,matched,ratios,...meta} of rows){
    output.push({...meta,fixed:describe(raw),equalArea:describe(matched),areaRatio:describe(ratios)})
  }
  return JSON.parse(JSON.stringify(output,(k,v)=>typeof v==='number'?+v.toFixed(7):v))
}
function run(){
  const index=Number(process.argv[2])
  const conf=index===10?configs[0]:configs[index]
  if(!conf)throw Error('use 0 through 10')
  save('precision-'+index,precisionRun(...conf,1000,index===10 ? .25 : .5))
}
run()
