import {projection,polygons,sections,dist,area,fill,clip,buffer,signed} from './geometry.mjs'
import {data,save} from './loader.mjs'
import {difference,boundary} from './control.mjs'
import {snapshot} from './december.mjs'

async function earlier(){
  const url='https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874/layers/atsb-2014-2017-all-coverage.geojson'
  const r=await fetch(url)
  if(!r.ok)throw Error(r.status)
  return r.json()
}
function common(a,b){
  const out=new Map()
  for(const [i,x] of a){
    const row=clip(x,b.get(i))
    if(row.length)out.set(i,row)
  }
  return out
}
function residual(old,dec,id,h=.02,callback=null){
  const gap0=polygons(data.gaps,x=>x)[id-1], [x,y]=gap0[0][0]
  const proj=projection(x,y), gap=polygons(data.gaps,proj)[id-1]
  const radius=Math.max(...gap[0].map(p=>Math.hypot(...p)))
  const centre=[0,0]
  const close=(s,w)=>dist(centre,s.a,s.b)<=radius+w
  const historic=polygons(old,proj), shade=polygons(data.shade,proj)
  const raw=fill([gap],h)
  const mapped=fill(historic,h),later=fill(shade,h)
  const ge=boundary([gap]),he=boundary(historic).filter(s=>close(s,.5))
  const se=boundary(shade).filter(s=>close(s,5))
  const src=dec.positions.filter(p=>p.utc>='2026-12-06'&&p.utc<'2026-12-12')
  const times={dec:{ship:src.map(p=>[p.utc+'Z',p.lat,p.lon])}}
  const lines=id===24?sections(times,5,0,[80,110,-43,-22],1,proj):
    sections(data.tracks,5,0,undefined,2.5,proj).filter(s=>s.group==='early')
  const follow=buffer(lines.filter(s=>close(s,2.5)),2.5,h)
  const published=fill(polygons(data.proxy,proj),h)
  const distances=[0,1,2,3,5].map(r=>[r,r?buffer(se,r,h):new Map()])
  const rows=[]
  for(const m of [0,.15,.25,.5]){
    const core=difference(raw,mapped,later, m?buffer(he,m,h):new Map(),m?buffer(ge,m,h):new Map())
    for(const [w,band] of distances){
      const left=difference(core,band)
      if(callback&&m===.15&&w===3)callback(common(common(left,follow),published),proj,x,y,lines)
      rows.push({id,h,m,w,original:area(h,raw),oldMapped:area(h,raw,mapped),
        outside:area(h,left),nearTrack:area(h,left,follow),nearPublished:area(h,left,published),
        nearBoth:area(h,left,published,follow)})
    }
  }
  return rows
}
async function run(){
  const old=await earlier(),dec=await snapshot()
  const out=[]
  for(const h of [.05,.02,.01])for(const id of [1,3,24])out.push(...residual(old,dec,id,h))
  save('residual',JSON.parse(JSON.stringify(out,(k,v)=>typeof v==='number'?+v.toFixed(6):v)))
}
export {earlier,residual}
if(import.meta.url===new URL('file:'+process.argv[1]).href)run()
