// Run python3 survey.py first to download and verify public inputs.
import {readFileSync,writeFileSync,mkdirSync} from 'node:fs'
const geo=name=>JSON.parse(readFileSync('data/'+name+'.geojson','utf8'))
const tracks={}
for(const file of ['sc1.js','sc2.js','sc3.js','sc4.js','phase1.js','phase2.js','phase3.js']){
  const raw=readFileSync('data/'+file,'utf8')
  tracks[file]=JSON.parse(raw.slice(6,raw.lastIndexOf('}')+1)).data
}
const data={tracks,gaps:geo('atsb-2014-2017-gaps'),shade:geo('oi-2018-coverage-traced'),
  proxy:geo('oi-2025-ship'),sites:geo('oi-2018-sites'),arc:geo('arc7')}
function save(name,rows){
  mkdirSync('results',{recursive:true})
  writeFileSync('results/'+name+'.json',JSON.stringify(rows,null,2)+'\n')
}
export {data,save}
