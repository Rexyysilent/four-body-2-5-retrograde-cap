"use strict";
const byId=id=>document.getElementById(id);
const data=JSON.parse(byId("data").textContent);
const colors=["#79e3c1","#ffb975","#a1c7ff","#deb0fb"];
const rgbs=colors.map(hex=>[1,3,5].map(i=>parseInt(hex.slice(i,i+2),16)/255));
const stage=byId("stage"), overlay=byId("labels");
let canvas=byId("sky"), gl, ctx2d, program, buffer, coord, color, units, size, mode, head;
let result=null, paths=[], strips=[], lines=[], bodyLabels=[];
let phase=0, playing=!matchMedia("(prefers-reduced-motion: reduce)").matches, last=0;
let width=1,height=1,scale=1,ratio=1,dirty=true,activeWorker=null;

function shader(type,source){
  const s=gl.createShader(type);
  gl.shaderSource(s,source);gl.compileShader(s);
  if(!gl.getShaderParameter(s,gl.COMPILE_STATUS)) throw Error(gl.getShaderInfoLog(s));
  return s;
}

function setupRenderer(){
  try{
    gl=canvas.getContext("webgl",{alpha:false,antialias:true});
    if(!gl) throw Error("WebGL unavailable");
    const vs=shader(gl.VERTEX_SHADER,
      "attribute vec3 coord; uniform vec2 units; uniform float size; varying float p; void main(){gl_Position=vec4(coord.xy*units,0.,1.);gl_PointSize=size;p=coord.z;}");
    const fs=shader(gl.FRAGMENT_SHADER,
      "precision mediump float; uniform vec3 ink; uniform float head; uniform int mode; varying float p; void main(){float a=1.;vec3 c=ink;if(mode==1){float age=fract(head-p+1.);a=.72+.28*exp(-9.*age);}if(mode==2){float d=length(gl_PointCoord-.5)*2.;if(d>1.)discard;a=1.-smoothstep(.83,1.,d);c=mix(ink*.50,ink,1.-smoothstep(.60,.78,d));}gl_FragColor=vec4(c,a);}");
    program=gl.createProgram();
    gl.attachShader(program,vs);gl.attachShader(program,fs);gl.linkProgram(program);
    if(!gl.getProgramParameter(program,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(program));
    gl.useProgram(program);gl.enable(gl.BLEND);gl.blendFunc(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA);
    buffer=gl.createBuffer();gl.bindBuffer(gl.ARRAY_BUFFER,buffer);
    coord=gl.getAttribLocation(program,"coord");gl.enableVertexAttribArray(coord);gl.vertexAttribPointer(coord,3,gl.FLOAT,false,0,0);
    [color,units,size,mode,head]=["ink","units","size","mode","head"].map(k=>gl.getUniformLocation(program,k));
    byId("renderer").textContent="WEBGL · 2D";
  }catch{
    gl=null;
    // A canvas can bind only one rendering context. Keep the orbit usable if
    // the device lacks WebGL or the driver rejects the shaders.
    const copy=canvas.cloneNode(false);canvas.replaceWith(copy);canvas=copy;
    ctx2d=canvas.getContext("2d");byId("renderer").textContent="CANVAS 2D FALLBACK";
  }
}

function fit(){
  width=stage.clientWidth;height=stage.clientHeight;
  ratio=Math.min(devicePixelRatio||1,2);
  canvas.width=Math.round(width*ratio);canvas.height=Math.round(height*ratio);
  const outerRadius=Math.max(1,...paths.map(path=>{
    let r=0;for(let k=0;k<path.length;k+=3) r=Math.max(r,Math.hypot(path[k],path[k+1]));return r;
  }));
  scale=Math.min(width/(2*outerRadius+.55),height/(2*outerRadius+.36));
  if(gl)gl.viewport(0,0,canvas.width,canvas.height);
  overlay.replaceChildren();
  const tick=(x,y,label)=>{
    const node=document.createElement("span");node.className="axis-label";node.textContent=label;
    node.style.left=(width/2+x*scale+4)+"px";node.style.top=(height/2-y*scale+2)+"px";overlay.append(node);
  };
  lines=[];
  for(let k=-Math.ceil(width/(2*scale));k<=width/(2*scale);k+=.5){
    lines.push({p:new Float32Array([k,-height/scale,0,k,height/scale,0]),axis:k===0});
    if(Number.isInteger(k)&&k!==0&&Math.abs(k)*scale<width/2-25)tick(k,0,String(k));
  }
  for(let k=-Math.ceil(height/(2*scale));k<=height/(2*scale);k+=.5){
    lines.push({p:new Float32Array([-width/scale,k,0,width/scale,k,0]),axis:k===0});
    if(Number.isInteger(k)&&k!==0&&Math.abs(k)*scale<height/2-10)tick(0,k,String(k));
  }
  tick(0,0,"0");tick((width/2-23)/scale,0,"x");tick(0,(height/2-7)/scale,"y");
  bodyLabels=data.labels.map((name,i)=>{
    const el=document.createElement("span");el.className="bodylabel";el.style.color=colors[i];el.textContent=name;overlay.append(el);return el;
  });
  strips=paths.map(ribbon);
  dirty=true;
}

function ribbon(path){
  // A triangle strip keeps trajectory widths constant across WebGL drivers.
  const points=path.length/3, tri=new Float32Array(points*6);
  for(let k=0;k<points;k++){
    const previous=k===0?points-2:k-1, next=k===points-1?1:k+1;
    const dx=path[3*next]-path[3*previous],dy=path[3*next+1]-path[3*previous+1];
    const factor=1.05/(scale*Math.max(1e-12,Math.hypot(dx,dy)));
    tri.set([path[3*k]-dy*factor,path[3*k+1]+dx*factor,path[3*k+2],
             path[3*k]+dy*factor,path[3*k+1]-dx*factor,path[3*k+2]],6*k);
  }
  return tri;
}

function makePaths(){
  if(!result)return;
  const n=result.count, rotating=byId("frame").value==="rotating";
  paths=data.labels.map((_,b)=>{
    const out=new Float32Array((n+1)*3);
    for(let i=0;i<=n;i++){
      const angle=rotating?-2*Math.PI*i/n:0,c=Math.cos(angle),s=Math.sin(angle);
      const x=result.path[8*i+2*b],y=result.path[8*i+2*b+1];
      out.set([c*x-s*y,s*x+c*y,i/n],3*i);
    }
    return out;
  });
  fit();
}

function drawGL(points,style,type,tint,diameter=1){
  gl.bufferData(gl.ARRAY_BUFFER,points,gl.STREAM_DRAW);
  gl.uniform3fv(color,tint);gl.uniform1i(mode,style);gl.uniform1f(size,diameter*ratio);
  gl.drawArrays(type,0,points.length/3);
}
function draw2D(points,stroke,widthPx){
  ctx2d.beginPath();ctx2d.strokeStyle=stroke;ctx2d.lineWidth=widthPx;
  for(let k=0;k<points.length;k+=3){
    const x=width/2+points[k]*scale,y=height/2-points[k+1]*scale;
    if(k===0)ctx2d.moveTo(x,y);else ctx2d.lineTo(x,y);
  }
  ctx2d.stroke();
}
function draw(){
  if(gl){
    gl.clearColor(16/255,43/255,45/255,1);gl.clear(gl.COLOR_BUFFER_BIT);
    gl.uniform2f(units,2*scale/width,2*scale/height);gl.uniform1f(head,phase);
    for(const line of lines)drawGL(line.p,0,gl.LINES,line.axis?[.26,.38,.36]:[.13,.24,.24]);
    strips.forEach((p,b)=>drawGL(p,1,gl.TRIANGLE_STRIP,rgbs[b]));
  }else if(ctx2d){
    ctx2d.setTransform(ratio,0,0,ratio,0,0);ctx2d.clearRect(0,0,width,height);
    lines.forEach(line=>draw2D(line.p,line.axis?"#425f5c":"#213e3c",1));
    paths.forEach((p,b)=>draw2D(p,colors[b],1.5));
  }
  paths.forEach((path,b)=>{
    const sample=phase*result.count,i=Math.min(result.count-1,Math.floor(sample)),f=sample-i;
    const point=new Float32Array([0,0,phase]);
    for(let axis=0;axis<2;axis++)point[axis]=(1-f)*path[3*i+axis]+f*path[3*i+3+axis];
    const x=width/2+point[0]*scale,y=height/2-point[1]*scale,diameter=9+5*Math.sqrt(data.masses[b]);
    if(gl)drawGL(point,2,gl.POINTS,rgbs[b],diameter);
    else if(ctx2d){ctx2d.fillStyle=colors[b];ctx2d.beginPath();ctx2d.arc(x,y,diameter/2,0,2*Math.PI);ctx2d.fill();}
    bodyLabels[b].style.transform="translate("+Math.round(x+8)+"px,"+Math.round(y-16)+"px)";
  });
  byId("phase").value=Math.round(phase*10000);byId("clock").textContent=phase.toFixed(3)+" T";
}
function animate(t){
  if(last && playing && result){phase=(phase+Math.min((t-last)/1000,.1)*Number(byId("speed").value)/18)%1;dirty=true;}
  if(dirty){draw();dirty=false;}
  last=t;requestAnimationFrame(animate);
}
function playback(value){
  playing=value;const word=playing?"Pause":"Play";byId("play").textContent=word;byId("play").setAttribute("aria-label",word+" playback");
}
function save(content,type,filename){
  const a=document.createElement("a"),url=URL.createObjectURL(new Blob([content],{type}));
  a.href=url;a.download=filename;a.click();setTimeout(()=>URL.revokeObjectURL(url),5000);
}
const exp=x=>x.toExponential(2).replace("e-","e−");
function showRun(r){
  byId("position").textContent=exp(r.position);byId("velocity").textContent=exp(r.velocity);
  byId("distance").textContent=r.pair.split("").join("–")+"  "+r.distance.toFixed(6);
  byId("drift").textContent=exp(r.maxDrift);byId("modes").textContent=r.modes.length+" / 4";
  const passed=r.position<1e-6&&r.velocity<1e-6&&r.relativeClosure<1e-6&&r.maxDrift<1e-7&&r.symplecticError<1e-7&&r.distance>.3589&&r.modes.length===4;
  const el=byId("status");el.textContent=passed?"Passed":"Review";el.dataset.kind=passed?"ok":"warn";
  byId("runinfo").textContent="RK4 · "+r.steps.toLocaleString("en-US")+" steps · one full inertial period";
  byId("spectrum").replaceChildren();
  r.modes.forEach((m,i)=>{
    const tr=document.createElement("tr");
    for(const text of [String(i+1),m.index.toFixed(7),m.real.toFixed(7)+" ± "+m.imag.toFixed(7)+"i"]){
      const td=document.createElement("td");td.textContent=text;tr.append(td);
    }byId("spectrum").append(tr);
  });
  byId("defect").textContent="Symplectic defect "+exp(r.symplecticError)+" · relative return error "+exp(r.relativeClosure);
}
function verify(){
  if(activeWorker)activeWorker.terminate();
  const n=Number(byId("resolution").value), status=byId("status"), button=byId("verify");
  button.disabled=true;status.textContent="Integrating";delete status.dataset.kind;
  const url=URL.createObjectURL(new Blob([byId("solver").textContent],{type:"text/javascript"}));
  function finish(){if(activeWorker)activeWorker.terminate();activeWorker=null;URL.revokeObjectURL(url);button.disabled=false;}
  function fail(message){finish();status.textContent="Run failed";status.dataset.kind="warn";byId("runinfo").textContent=message;}
  try{
    activeWorker=new Worker(url);
    activeWorker.onmessage=({data:r})=>{
      if(r.error){fail(r.error);return;}
      finish();result=r;makePaths();showRun(r);
    };
    activeWorker.onerror=e=>fail(e.message||"Worker unavailable. Open the downloaded HTML in a browser with local workers enabled.");
    activeWorker.postMessage({data,n});
  }catch(e){fail(e.message);}
}

data.bodies.forEach((b,i)=>{
  const dot='<span class="swatch" style="background:'+colors[i]+'"></span>';
  byId("legend").insertAdjacentHTML("beforeend","<span>"+dot+b.label+" · "+b.mass.toFixed(1)+"</span>");
  byId("bodies").insertAdjacentHTML("beforeend","<tr><td>"+dot+b.label+"</td><td>"+b.mass.toFixed(1)+"</td>"+
    [b.x,b.y,b.vx,b.vy].map(k=>"<td>"+(k===0?"0":k.toFixed(8))+"</td>").join("")+"</tr>");
});
const tabs=[...document.querySelectorAll('[role="tab"]')];
function activate(tab){
  tabs.forEach(item=>{
    const selected=item===tab;item.setAttribute("aria-selected",selected);item.tabIndex=selected?0:-1;
    byId(item.getAttribute("aria-controls")).hidden=!selected;
  });
}
tabs.forEach((tab,i)=>{
  tab.onclick=()=>activate(tab);
  tab.onkeydown=e=>{
    const key=e.key;let next;
    if(key==="ArrowRight")next=(i+1)%3;else if(key==="ArrowLeft")next=(i+2)%3;else if(key==="Home")next=0;else if(key==="End")next=2;else return;
    e.preventDefault();activate(tabs[next]);tabs[next].focus();
  };
});
byId("download").onclick=()=>save(byId("data").textContent,"application/json","orbit.json");
byId("get-proof").onclick=()=>save(byId("certificate").textContent,"text/x-python","certify.py");
byId("play").onclick=()=>playback(!playing);
byId("phase").oninput=()=>{playback(false);phase=Number(byId("phase").value)/10000;dirty=true;};
byId("frame").onchange=makePaths;byId("verify").onclick=verify;
byId("resolution").onchange=()=>{byId("runinfo").textContent="Selected "+Number(byId("resolution").value).toLocaleString("en-US")+" steps. Run verification to update the readings.";};
setupRenderer();activate(tabs[0]);playback(playing);fit();new ResizeObserver(fit).observe(stage);
requestAnimationFrame(animate);verify();
