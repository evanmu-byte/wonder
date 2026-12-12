import {projection,sections,dist,signed,polygons} from './geometry.mjs'
import {data,save} from './loader.mjs'

async function getTable(){
  const url='https://raw.githubusercontent.com/byrohan/wonder/511adac4a06ccaf7b29be295f183a60390dfedce/find-mh370-and-novelty-related-to-it/results/context.csv'
  const r=await fetch(url)
  if(!r.ok)throw Error(r.status)
  return r.text()
}
function check(csv){
  const rows=csv.trim().split(/\r?\n/).slice(1)
  if(rows.length!==44)throw Error('Unexpected rows')
  return rows.map(line=>{
    const [rank,lon,lat,reported]=line.split(',').map(Number)
    const proj=projection(lon,lat), p=proj([lon,lat])
    const d=signed(p,polygons(data.shade,proj))
    const record={rank,lon,lat,shade:d,change:d-reported}
    const segs=sections(data.tracks,100,0,[80,110,-43,-22],2.5,proj)
    for(const name of ['2018','early','official','other']){
      const source=segs.filter(s=>name==='official'?['M25','J26'].includes(s.group):
        name==='2018'?s.group===name&&s.day>='2018-01-22'&&s.day<='2018-05-27':s.group===name)
      const nearest=(cut)=>{
        const matches=source.filter(s=>s.speed<cut)
        if(!matches.length)return null
        const [km,day,speed]=matches.map(s=>[dist(p,s.a,s.b),s.day,s.speed]).sort((a,b)=>a[0]-b[0])[0]
        return {km,day,speed}
      }
      record[name]={slow:nearest(5),any:nearest(100)}
    }
    return record
  })
}
async function run(){
  const rows=check(await getTable())
  save('centres',JSON.parse(JSON.stringify(rows,(k,v)=>typeof v==='number'?+v.toFixed(5):v)))
}
export {getTable}
if(import.meta.url===new URL('file:'+process.argv[1]).href)run()
