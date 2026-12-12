// Check the published outputs offline. This does not fetch any data.
import {readFileSync} from 'node:fs'
const read=name=>JSON.parse(readFileSync('results/'+name,'utf8'))
const get=name=>read(name+'.json')
function check(ok,reason){if(!ok)throw Error(reason)}
function near(x,y,tolerance=.001){check(Math.abs(x-y)<=tolerance,x+' vs '+y)}
const gaps=get('perGap')
check(gaps.length===40&&gaps.filter(g=>g.published>0).map(g=>g.id).join(',')==='1,3','gap IDs')
near(gaps.reduce((v,g)=>v+g.published,0),61.453,.01)
near(gaps.reduce((v,g)=>v+g.shaded,0),471.865,.02)
const base=get('segments').filter(r=>r.h===.01)
const group=name=>base.find(x=>x.group===name)
near(group('all').n,group('early').n+group('official').n+group('other').n)
near(group('all').inGaps,group('early').inGaps)
near(group('adjusted').area,7571,.05)
const sensitivity=get('segmentSensitivity')
check(sensitivity.length===120&&sensitivity.every(x=>x.inGaps===0),'calendar robustness')
for(const b of get('bounds')){
  near(Math.min(...b.distances.map(e=>e.distance)),b.closest.distance)
  if(b.group==='contract'&&b.cut<=8)near(b.closest.distance,24.5171)
}
const candidates=get('centres')
check(candidates.length===44&&candidates.every(c=>Math.abs(c.change)<.014),'R4 map check')
check(get('december').every(d=>d.gaps.filter(g=>g.distance===0).map(g=>g.id).join(',')==='24'),'December crossings')
const offsets=get('offsets')
check(offsets.base.length===5&&offsets.tests.find(t=>t.r===.3).revisit24===3600,'offsets')
const lights=get('lights')
check(lights.rows.filter(r=>r.cluster&&r.km<.27).length===4,'satellite matches')
near(lights.rows.find(r=>r.utc.startsWith('2026-01-17')).km,62.3334)
check(lights.tests.metrics.every(m=>m.asMany===1),'date controls')
const residual=get('residual').find(r=>r.id===1&&r.h===.01&&r.m===.15&&r.w===3)
near(residual.nearBoth,2.49533)
const feature=read('records.geojson').features[0]
near(feature.properties.cell_area_km2,residual.nearBoth,.005)
const ring=feature.geometry.coordinates[0]
check(String(ring[0])===String(ring[ring.length-1]),'open polygon')
const disk=get('witness').find(r=>r.id===1&&r.w===3&&r.m===.15&&r.shrink===0)
const d=disk.evidence
near(disk.best,Math.min(d.gapDepth-.15,d.oldDistance-.15,d.shadingDistance-3,d.publishedDepth,2.5-d.trackDistance))
const hold=get('holdout').filter(x=>x.guard===3&&x.outer===20&&x.h===.1&&x.model==='radius')
check(hold.length===4&&hold.map(r=>r.r).join(',')==='17,15,15,15','fold radii')
const timing=get('timing').filter(r=>!r.site&&r.r===10)
check(timing.length===10&&timing.every(r=>r.delta<0),'rotation results')
for(let i=0;i<=10;i++){
  const rows=get('precision-'+i)
  const row=rows.find(r=>!r.site&&r.r===10)
  check(row.equalArea.n===999&&row.equalArea.delta<0,'matched-area results')
  const bySite=rows.filter(r=>r.r===10&&r.site)
  near(row.equalArea.actual,bySite.reduce((v,r)=>v+r.equalArea.actual,0)/4)
}
console.log('Output checks passed.')
