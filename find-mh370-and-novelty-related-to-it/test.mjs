import {xy,sections,dist,polygons,signed,fill,clip,buffer,area,fit,width} from './geometry.mjs'
import {data} from './loader.mjs'

function verify(){
  function near(a,b,tol=1e-8){
    if(!Number.isFinite(a)||Math.abs(a-b)>tol)throw Error(a+' vs '+b)
  }
  const h=.002
  for(const b of [[0,0],[0,5],[5,0],[-3,4],[.001,5]]){
    const a=[0,0],r=2.5,cap=buffer([{a,b},{a:b,b:a}],r,h)
    near(area(h,cap),Math.PI*r*r+2*r*Math.hypot(...b),.001)
    near(dist(a,a,b),0)
  }
  const ring=[[0,0],[0,4],[4,4],[4,0],[0,0]],hole=ring.map(([x,y])=>[1+x/2,1+y/2])
  const box=fill([[ring,hole]],h)
  near(area(h,box),12)
  near(area(h,box,fill([[hole]],h)),0)
  near(signed([2,2],[[ring,hole]]),1)
  near(signed([.5,.5],[[ring,hole]]),-.5)
  near(width(clip([1,3,5,7],[2,6])),2)
  near(area(.01,fill(polygons(data.gaps),.01)),822.36,.03)
  near(sections(data.tracks).filter(s=>s.group!=='2018').length,876)
  return 'Passed'
}
console.log(verify())
