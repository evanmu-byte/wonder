import {readFileSync} from 'node:fs'
import {save} from './loader.mjs'
const scenarios=[[.1,3,20,1],[.05,3,20,1],[.1,1,20,1],[.1,5,20,1],[.1,3,10,1],[.1,3,40,1],[.025,3,20,0]]
function evaluate(rows){
  const keys=new Map()
  for(const r of rows){
    const key=[r.mode,r.cut,r.r].join('/')
    if(!keys.has(key))keys.set(key,[])
    keys.get(key).push(r)
  }
  const summary=[]
  for(const site of [1,2,3,4]){
    for(const model of ['fixed','calendar','radius','joint','fast','all']){
      if(model==='joint'&&!rows.some(x=>x.cut!==5))continue
      const candidates=[]
      for(const [key,set] of keys){
        if(set.length!==4||new Set(set.map(r=>r.site)).size!==4)throw Error('incomplete fold')
        const row=set.find(r=>r.site===site)
        const {mode,cut,r}=row
        if(model==='joint'&&mode!=='slow')continue
        if(model==='fast'&&mode!=='fast')continue
        if(model==='all'&&!(mode==='slow'&&cut===100))continue
        if(['fixed','calendar','radius'].includes(model)&&!(mode==='slow'&&cut===5))continue
        if(model==='fixed'&&r!==2.5||model==='calendar'&&r!==4.807425)continue
        const train=set.filter(u=>u.site!==site).reduce((s,x)=>s+x.youden,0)/3
        candidates.push({model,train:+train.toFixed(7),...row})
      }
      candidates.sort((a,b)=>b.train-a.train||a.r-b.r||a.cut-b.cut)
      if(candidates.length)summary.push(candidates[0])
    }
  }
  return summary
}
function run(){
  const all=[]
  for(const sc of scenarios){
    const rows=[1,2,3,4].flatMap(site=>JSON.parse(readFileSync('results/site-'+[site,...sc].join('-')+'.json')))
    all.push(...evaluate(rows))
  }
  save('holdout',all)
}
run()
