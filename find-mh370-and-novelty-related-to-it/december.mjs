import {sections,polygons,projection,dist} from './geometry.mjs'
import {save,data} from './loader.mjs'
import {nearest} from './bounds.mjs'
import {getTable} from './centres.mjs'
async function snapshot(){
  const url='https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/21332fff9d489c4958d5f2eee396028cc135aa17/sources/caption-positions.json'
  const r=await fetch(url)
  if(!r.ok)throw Error(r.status)
  return r.json()
}
function december(snapshot,context){
  const rows=snapshot.positions.filter(p=>p.utc>='2026-12-06'&&p.utc<'2026-12-12')
  const times=rows.map(p=>p.utc)
  if(rows.length!==288||times.slice(1).some((t,i)=>Date.parse(t.replace(' ','T')+'Z')-Date.parse(times[i].replace(' ','T')+'Z')!==1800000))throw Error('check time grid')
  const centres=context.trim().split(/\r?\n/).slice(1).map(line=>line.split(',').slice(0,3).map(Number))
  const results=[]
  for(const phase of ['full','hour','half']){
    const obs=rows.filter(p=>phase==='full'||p.utc.endsWith(phase==='hour'?':00':':30'))
    const tracks={dec:{vessel:obs.map(p=>[p.utc+'Z',p.lat,p.lon])}}
    for(const cut of [3,5,8,100]){
      const s=sections(tracks,cut,0,[80,110,-43,-22],1)
      const gaps=polygons(data.gaps).map((p,i)=>({id:i+1,...nearest(p,s)}))
      const sites=centres.map(([rank,x,y])=>{
        const proj=projection(x,y),p=proj([x,y])
        const lines=sections(tracks,cut,0,[80,110,-43,-22],1,proj)
        const km=Math.min(...lines.map(l=>dist(p,l.a,l.b)))
        return {rank,km:+km.toFixed(4)}
      })
      results.push({phase,cut,n:s.length,gaps,sites})
    }
  }
  return results
}
async function run(){
  save('december',december(await snapshot(),await getTable()))
}
export {snapshot}
if(import.meta.url===new URL('file:'+process.argv[1]).href)run()
