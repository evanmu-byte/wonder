import {xy,sections,dist,polygons,signed,fill,buffer,area,fit} from './geometry.mjs'
import {data,save} from './loader.mjs'

function compare(h,cut=5,offset=0,gap=2.5,detail=false){
  const segs=sections(data.tracks,cut,offset,undefined,gap).filter(x=>x.group!=='2018')
  const ref=fill(polygons(data.proxy),h),gaps=fill(polygons(data.gaps),h)
  const shade=detail?fill(polygons(data.shade),h):null
  const contract=segs.filter(x=>['M25','J26'].includes(x.group))
  const early=segs.filter(x=>x.group==='early')
  const rows=[]
  function measure(group,list,r){
    const b=buffer(list,r,h),a=area(h,b),inter=area(h,ref,b),inGaps=area(h,b,gaps)
    const row={h,cut,offset,gap,group,n:list.length,r,area:a,shared:inter,
      iou:inter/(area(h,ref)+a-inter),inGaps,insidePublishedGaps:area(h,b,gaps,ref)}
    if(detail)row.gapsBeyondShade=inGaps-area(h,gaps,b,shade)
    rows.push(row)
    return b
  }
  if(detail){
    measure('all',segs,2.5)
    measure('allAdjusted',segs,fit(segs,h))
    measure('early',early,2.5)
    measure('other',segs.filter(x=>x.group==='other'),2.5)
    measure('M25',segs.filter(x=>x.group==='M25'),2.5)
    measure('J26',segs.filter(x=>x.group==='J26'),2.5)
  }
  measure('official',contract,2.5)
  measure('adjusted',contract,fit(contract,h))
  return rows
}

function perGap(h=.005){
  const segs=sections(data.tracks).filter(x=>x.group!=='2018')
  const official=segs.filter(s=>['M25','J26'].includes(s.group))
  const early=buffer(segs.filter(s=>s.group==='early'),2.5,h)
  const ref=fill(polygons(data.proxy),h),shade=fill(polygons(data.shade),h)
  const geo=polygons(data.gaps,x=>x)
  return polygons(data.gaps).map((poly,i)=>{
    const g=fill([poly],h),p=area(h,g,ref)
    const xs=geo[i][0].map(pt=>pt[0]),ys=geo[i][0].map(pt=>pt[1])
    // Conservative lower bound on distance to the entire polygon by
    // enclosing it in a disk around an arbitrary vertex.
    const v=poly[0][0],rad=Math.max(...poly[0].map(q=>dist(q,v,v)))
    const lb=Math.max(0,Math.min(...official.map(s=>dist(v,s.a,s.b)))-rad)
    return {id:i+1,west:Math.min(...xs),south:Math.min(...ys),east:Math.max(...xs),north:Math.max(...ys),
      area:area(h,g),shaded:area(h,g,shade),published:p,publishedOutside:p-area(h,g,ref,shade),
      early:area(h,g,early),both:area(h,g,ref,early),officialLowerBound:lb}
  })
}
const round=rows=>JSON.parse(JSON.stringify(rows,(k,v)=>typeof v==='number'?+v.toFixed(6):v))
function run(){
  const main=[.1,.04,.01].flatMap(h=>compare(h,5,0,2.5,true))
  save('segments',round(main))
  save('perGap',round(perGap()))
  const sens=[]
  for(const cut of [3,4,5,6,8])for(const offset of [-12,-6,0,6,8,12])
    for(const gap of [1,2.5])sens.push(...compare(.08,cut,offset,gap))
  save('segmentSensitivity',round(sens))
}
run()
