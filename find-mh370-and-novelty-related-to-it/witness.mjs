import {projection,polygons,dist,sections,signed} from './geometry.mjs'
import {data,save} from './loader.mjs'
import {earlier} from './residual.mjs'

// Spatial index for ray parity and clipped signed distances.
function index(polys){
  function partition(edges){
    let l=Infinity,r=-Infinity,b=Infinity,t=-Infinity
    for(const edge of edges)for(const [x,y] of edge){
      l=Math.min(l,x);r=Math.max(r,x);b=Math.min(b,y);t=Math.max(t,y)
    }
    const node={l,r,b,t}
    if(edges.length<=10)node.edges=edges
    else{
      const k=r-l>t-b?0:1
      edges.sort((p,q)=>p[0][k]+p[1][k]-q[0][k]-q[1][k])
      const j=edges.length>>1
      node.left=partition(edges.slice(0,j))
      node.right=partition(edges.slice(j))
    }
    return node
  }
  const roots=polys.map(poly=>partition(poly.flatMap(r=>r.slice(1).map((p,i)=>[r[i],p]))))
  return function query(p){
    const [x,y]=p
    let ans=Infinity
    for(const root of roots){
      if(x<root.l-12||x>root.r+12||y<root.b-12||y>root.t+12)continue
      let inside=false,d=12
      function visit(node){
        const {l,r,b,t}=node
        if((y<b||y>t||x>r)&&(x<l-d||x>r+d||y<b-d||y>t+d))return
        if(node.edges){
          for(const [a,c] of node.edges){
            if((a[1]>y)!==(c[1]>y)&&x<a[0]+(y-a[1])*(c[0]-a[0])/(c[1]-a[1]))inside=!inside
            d=Math.min(d,dist(p,a,c))
          }
        }else{visit(node.left);visit(node.right)}
      }
      visit(root)
      ans=Math.min(ans,inside?-d:d)
    }
    return Math.min(ans,12)
  }
}
function inverse(p,proj,lon,lat){
  for(let i=0;i<9;i++){
    const [x,y]=proj([lon,lat])
    lon+=(p[0]-x)/(111*Math.cos(lat*Math.PI/180));lat+=(p[1]-y)/111
  }
  if(dist(p,proj([lon,lat]),proj([lon,lat]))>1e-6)throw Error('projection')
  return [lon,lat]
}
function setup(old,id){
  const [lon,lat]=polygons(data.gaps,x=>x)[id-1][0][0]
  const proj=projection(lon,lat)
  const gap=polygons(data.gaps,proj)[id-1],pts=gap[0]
  const oldPolys=polygons(old,proj),oiPolys=polygons(data.shade,proj),refPolys=polygons(data.proxy,proj)
  const historic=index(oldPolys),oi=index(oiPolys),ref=index(refPolys),target=index([gap])
  const track=sections(data.tracks,5,0,undefined,2.5,proj).filter(s=>s.group==='early')
  const xs=pts.map(p=>p[0]),ys=pts.map(p=>p[1])
  const left=Math.min(...xs),bottom=Math.min(...ys),right=Math.max(...xs),top=Math.max(...ys)
  // Clearance is the minimum of 1-Lipschitz margins. Distance to
  // a union uses the closest member. Within overlaps the interior
  // distance to a component boundary is conservative.
  function solve(m=.15,w=3,width=2.5,shrink=0,eps=.005){
    let best=0,found=null,calls=0
    const q=[[(left+right)/2,(bottom+top)/2,Math.max(right-left,top-bottom)/2]]
    while(q.length){
      const [x,y,h]=q.pop(),p=[x,y],diag=h*Math.SQRT2
      calls++
      const threshold=best+eps-diag
      const g=-target(p)-m
      if(g<threshold)continue
      const published=-ref(p)-shrink
      if(published<threshold)continue
      const shade=oi(p)-w
      if(shade<threshold)continue
      const original=historic(p)-m
      if(original<threshold)continue
      let path=Infinity,day=null
      for(const s of track){
        const d=dist(p,s.a,s.b)
        if(d<path){path=d;day=s.day}
      }
      const f=Math.min(g,published,shade,original,width-path)
      if(f>best){best=f;found={p,day}}
      if(f+diag<=best+eps)continue
      for(const i of [-1,1])for(const j of [-1,1])q.push([x+i*h/2,y+j*h/2,h/2])
    }
    let evidence=null
    if(found){
      const {p,day}=found
      const [x,y]=inverse(p,proj,lon,lat)
      const d=[-signed(p,[gap]),signed(p,oldPolys),signed(p,oiPolys),-signed(p,refPolys),
        Math.min(...track.map(s=>dist(p,s.a,s.b)))]
      if(Math.abs(best-Math.min(d[0]-m,d[1]-m,d[2]-w,d[3]-shrink,width-d[4]))>1e-6)throw Error('distance check')
      evidence={lon:x,lat:y,day,gapDepth:d[0],oldDistance:d[1],shadingDistance:d[2],publishedDepth:d[3],trackDistance:d[4]}
    }
    return {id,m,w,width,shrink,eps,best,calls,evidence}
  }
  return solve
}
function screen(old){
  const out=[]
  for(const id of [1,3]){
    const solve=setup(old,id)
    for(const m of [0,.15,.25])for(const w of [0,1,2,2.5,3,3.5,4,4.5,5])
      for(const shrink of [0,.25,.5,1])out.push(solve(m,w,2.5-shrink,shrink,.002))
  }
  return JSON.parse(JSON.stringify(out,(k,v)=>typeof v==='number'?+v.toFixed(7):v))
}
async function run(){save('witness',screen(await earlier()))}
export {inverse}
if(import.meta.url===new URL('file:'+process.argv[1]).href)run()
