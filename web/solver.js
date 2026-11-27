// Integrated in an isolated browser worker. All orbit and tangent calculations use Float64.
"use strict";
const labels = "ABCD";
const pairs = [[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const period = 2*Math.PI;
const geometry = [[0,0,0],[1,0,0],[0,0,1],[0,1,1]];
const zeros = n => new Float64Array(n);
const matrix = n => Array.from({length:n}, () => zeros(n));

function product(a,b) {
  const p=matrix(a.length);
  for(let i=0;i<p.length;i++) for(let k=0;k<p.length;k++) {
    for(let j=0;j<p.length;j++) p[i][j]+=a[i][k]*b[k][j];
  }
  return p;
}
function transpose(a) { return a.map((row,i)=>row.map((_,j)=>a[j][i])); }
function trace(a) {return a.reduce((s,row,i)=>s+row[i],0);}

function initial(data) {
  const state=zeros(16+16*12);
  for(let i=0;i<4;i++){
    const b=data.bodies[i];
    state.set([b.x,b.y],2*i);
    state.set([b.vx,b.vy],8+2*i);
    for(let j=0;j<3;j++) for(let axis=0;axis<2;axis++) for(const offset of [0,8]){
      const row=2*i+axis+offset, col=2*j+axis+(offset===0?0:6);
      state[16+12*row+col]=geometry[i][j];
    }
  }
  return state;
}

function derivative(z,d,m,tangent){
  d.fill(0);
  d.set(z.subarray(8,16),0);
  if(tangent) d.set(z.subarray(16+8*12),16);
  for(const [i,j] of pairs) {
    const a=2*i, b=2*j, x=z[b]-z[a], y=z[b+1]-z[a+1];
    const square=x*x+y*y, cube=1/(square*Math.sqrt(square));
    d[8+a]+=m[j]*x*cube; d[9+a]+=m[j]*y*cube;
    d[8+b]-=m[i]*x*cube; d[9+b]-=m[i]*y*cube;
    if(!tangent) continue;
    const xx=cube*(1-3*x*x/square), yy=cube*(1-3*y*y/square), xy=-3*cube*x*y/square;
    for(let k=0;k<12;k++){
      const ia=16+12*a+k, ib=16+12*b+k;
      const dx=z[ib]-z[ia], dy=z[ib+12]-z[ia+12];
      const fx=xx*dx+xy*dy, fy=xy*dx+yy*dy;
      d[ia+96]+=m[j]*fx; d[ia+108]+=m[j]*fy;
      d[ib+96]-=m[i]*fx; d[ib+108]-=m[i]*fy;
    }
  }
}

function rk4(state,m,h,tangent) {
  const [a,b,c,d,tmp]=Array.from({length:5},()=>zeros(state.length));
  function stage(slope,scale,next){
    for(let i=0;i<state.length;i++) tmp[i]=state[i]+scale*slope[i];
    derivative(tmp,next,m,tangent);
  }
  return function step(){
    derivative(state,a,m,tangent);
    stage(a,h/2,b); stage(b,h/2,c); stage(c,h,d);
    for(let i=0;i<state.length;i++) state[i]+=h*(a[i]+2*b[i]+2*c[i]+d[i])/6;
  };
}

function evalPoly(coeff,x){ return coeff.reduce((v,c)=>v*x+c,0); }
// Partition at the derivative's roots, so each open interval is monotone.
function simpleRoots(coeff,lo,hi){
  const degree=coeff.length-1;
  if(degree===1){
    const root=-coeff[1]/coeff[0];
    return lo<root && root<hi?[root]:[];
  }
  const cuts=[lo,...simpleRoots(coeff.slice(0,-1).map((c,i)=>c*(degree-i)),lo,hi),hi];
  const found=[];
  for(let j=1;j<cuts.length;j++){
    let l=cuts[j-1], r=cuts[j], fl=evalPoly(coeff,l);
    if(fl*evalPoly(coeff,r)>=0) continue;
    for(let k=0;k<54;k++){
      const mid=(l+r)/2, fm=evalPoly(coeff,mid);
      if(fm===0){l=r=mid;break;}
      if(fl*fm<0) r=mid;
      else {l=mid;fl=fm;}
    }
    found.push((l+r)/2);
  }
  return found;
}

function relativeModes(z,m){
  const a=matrix(12), identities=[[0,1],[2,3],[0,2]];
  const c=Math.cos(period/3), s=Math.sin(period/3);
  for(let i=0;i<3;i++) for(const shift of [0,8]) for(let k=0;k<12;k++){
    const [from,to]=identities[i];
    const value=(j,axis)=>z[16+12*(shift+2*j+axis)+k];
    const x=value(to,0)-value(from,0), y=value(to,1)-value(from,1);
    const row=2*i+(shift===0?0:6);
    a[row][k]=c*x+s*y; a[row+1][k]=-s*x+c*y;
  }
  const massSum=m.reduce((x,y)=>x+y), omega=matrix(12);
  const mean=[0,1,2].map(k=>geometry.reduce((v,b,i)=>v+m[i]*b[k],0)/massSum);
  for(let i=0;i<6;i++) for(let j=i%2;j<6;j+=2){
    const k=i>>1, l=j>>1;
    const weight=m.reduce((v,mass,id)=>v+mass*(geometry[id][k]-mean[k])*(geometry[id][l]-mean[l]),0);
    omega[i][6+j]=weight; omega[6+j][i]=-weight;
  }
  const test=product(transpose(a),product(omega,a));
  const symplecticError=Math.max(...test.map((row,i)=>Math.max(...row.map((v,j)=>Math.abs(v-omega[i][j])))));
  let p=a;
  const t=[];
  for(let k=1;k<=4;k++){
    t.push(trace(p)-4);
    if(k<4) p=product(p,a);
  }
  const sums=[t[0],t[1]+8,t[2]+3*t[0],t[3]+4*(t[1]+8)-8];
  const coeff=[1];
  for(let k=1;k<=4;k++){
    let v=0;
    for(let j=1;j<=k;j++) v+=coeff[k-j]*sums[j-1];
    coeff.push(-v/k);
  }
  const roots=simpleRoots(coeff,-2,2);
  const modes=roots.map(index=>{
    const angle=3*Math.acos(index/2);
    return {index,real:Math.cos(angle),imag:Math.abs(Math.sin(angle))};
  }).sort((a,b)=>b.real-a.real);
  return {modes,symplecticError};
}

function measure(z,m){
  let energy=0, distance=Infinity, pair="";
  for(let i=0;i<4;i++) energy+=m[i]*(z[8+2*i]**2+z[9+2*i]**2)/2;
  for(const [i,j] of pairs){
    const d=Math.hypot(z[2*i]-z[2*j],z[2*i+1]-z[2*j+1]);
    energy-=m[i]*m[j]/d;
    if(d<distance){distance=d;pair=labels[i]+labels[j];}
  }
  return {energy,distance,pair};
}

function run(data,n){
  const m=data.masses, start=initial(data), h=period/n;
  let z=start.slice(), step=rk4(z,m,h,true), spectrum;
  const count=1536, stride=n/count, path=zeros(8*(count+1));
  let distance=Infinity,pair="",maxDrift=0,relativeClosure=0;
  const e0=measure(z,m).energy;
  for(let k=0;k<=n;k++){
    if(k%stride===0) path.set(z.subarray(0,8),8*(k/stride));
    const stat=measure(z,m);
    maxDrift=Math.max(maxDrift,Math.abs((stat.energy-e0)/e0));
    if(stat.distance<distance){distance=stat.distance;pair=stat.pair;}
    if(k===n/3){
      const c=Math.cos(period/3),s=Math.sin(period/3);
      for(let j=0;j<16;j+=2){
        relativeClosure=Math.max(relativeClosure,Math.hypot(c*z[j]+s*z[j+1]-start[j],-s*z[j]+c*z[j+1]-start[j+1]));
      }
      spectrum=relativeModes(z,m);
      z=z.slice(0,16);step=rk4(z,m,h,false);
    }
    if(k<n) step();
  }
  const closure=offset=>Math.max(...[0,1,2,3].map(i=>Math.hypot(z[offset+2*i]-start[offset+2*i],z[offset+2*i+1]-start[offset+2*i+1])));
  return {path,count,steps:n,distance,pair,maxDrift,position:closure(0),velocity:closure(8),relativeClosure,...spectrum};
}

self.onmessage=event=>{
  try{
    const result=run(event.data.data,event.data.n);
    self.postMessage(result,[result.path.buffer]);
  } catch(err){self.postMessage({error:err.message});}
};
