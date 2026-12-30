// The turning model at the top of the home page. It is a stack of slices from build_volume.py, drawn from the far side to the near side;
// where it is cut, the scan itself is shown. Drag turns it, the height of the pointer moves the cut. Without WebGL 2 the picture in the page stays.
{
const box=document.querySelector('.model'),cv=box.querySelector('canvas'),calm=matchMedia('(prefers-reduced-motion:reduce)').matches;
const gl=cv.getContext('webgl2',{alpha:true,premultipliedAlpha:true,antialias:false,powerPreference:'high-performance'});
if(!gl)box.querySelectorAll('[data-r]').forEach(b=>b.hidden=true);
if(gl)(async()=>{
 const VS=`#version 300 es
 uniform mat4 M;uniform vec3 S;uniform float N,flip,gather,time;uniform int face;uniform float cut;out vec2 uv;out float d,far;
 void main(){vec2 c=vec2(gl_VertexID&1,gl_VertexID>>1);float k=float(gl_InstanceID);d=face>0?cut:((flip>0.?k:N-1.-k)+.5)/N;uv=c;
  float late=clamp(gather*1.9-abs(d-.5)*1.8,0.,1.);late=1.-pow(1.-late,3.);far=late;           // slices fly together, the middle ones first
  float z=(.5-d)*(1.+(1.-late)*2.2);vec2 p=(c-.5)*S.xy;float a=(1.-late)*(d-.5)*2.4;p=mat2(cos(a),sin(a),-sin(a),cos(a))*p;
  gl_Position=M*vec4(p.x,z*S.z,-p.y,1.);}   // x to the left of the patient, up to the head, toward the viewer to the front: not mirrored`;
 const FS=`#version 300 es
 precision highp float;precision highp int;uniform sampler2D T;uniform vec4 G;uniform int face;uniform float cut,N,ghost,up;in vec2 uv;in float d,far;out vec4 o;
 vec4 tile(float s){vec2 h=.5/G.zw,p=clamp(uv,h,1.-h);return texture(T,(vec2(mod(s,G.x),floor(s/G.x))+p)/G.xy);}
 vec4 at(float x){float n=G.x*G.y,s=clamp(x*n-.5,0.,n-1.),f=fract(s);return mix(tile(floor(s)),tile(min(floor(s)+1.,n-1.)),f);}
 void main(){vec4 c=at(d);
  if(face>0){float b=max(c.r,max(c.g,c.b)),a=smoothstep(.03,.14,b)*far;vec2 e=min(uv,1.-uv)*G.zw;float m=min(e.x,e.y),l=smoothstep(0.,.9,m)*(1.-smoothstep(1.4,2.6,m));
   o=vec4(c.rgb*a,a)+vec4(.66,.8,1.,.8)*l*.55*far;return;}
  float below=(d-cut)*up,k=smoothstep(-.004,.004,below);c*=mix(ghost,1.,k)*far;
  c.rgb+=vec3(.5,.7,1.)*c.a*exp(-abs(below)*60.)*.35;if(c.a<.004)discard;o=c;}`;
 const sh=(t,s)=>{const x=gl.createShader(t);gl.shaderSource(x,s);gl.compileShader(x);if(!gl.getShaderParameter(x,gl.COMPILE_STATUS))throw new Error(gl.getShaderInfoLog(x));return x};
 const P=gl.createProgram();gl.attachShader(P,sh(gl.VERTEX_SHADER,VS));gl.attachShader(P,sh(gl.FRAGMENT_SHADER,FS));gl.linkProgram(P);if(!gl.getProgramParameter(P,gl.LINK_STATUS))throw new Error(gl.getProgramInfoLog(P));gl.useProgram(P);
 const U=Object.fromEntries('M S N flip gather face cut T G ghost up'.split(' ').map(n=>[n,gl.getUniformLocation(P,n)]));
 gl.enable(gl.BLEND);gl.blendFunc(gl.ONE,gl.ONE_MINUS_SRC_ALPHA);gl.bindVertexArray(gl.createVertexArray());
 const info=await(await fetch('img/3d/models.json')).json(),have={};
 const texture=async src=>{const r=await fetch(src);if(!r.ok)throw new Error(src);const b=await createImageBitmap(await r.blob(),{premultiplyAlpha:'premultiply',colorSpaceConversion:'none'}),t=gl.createTexture();
  gl.bindTexture(gl.TEXTURE_2D,t);gl.pixelStorei(gl.UNPACK_PREMULTIPLY_ALPHA_WEBGL,true);gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA,gl.RGBA,gl.UNSIGNED_BYTE,b);b.close();
  for(const[k,v]of[[gl.TEXTURE_MIN_FILTER,gl.LINEAR],[gl.TEXTURE_MAG_FILTER,gl.LINEAR],[gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE],[gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE]])gl.texParameteri(gl.TEXTURE_2D,k,v);return t};
 const load=r=>have[r]||(have[r]=Promise.all([texture(`img/3d/${r}-model.webp`),texture(`img/3d/${r}-scan.webp`)]).then(([a,b])=>({r,a,b,...info[r]}),e=>{delete have[r];throw e}));
 const tabs=[...box.querySelectorAll('[data-r]')],open=box.querySelector('.open'),pause=box.querySelector('.pause');
 let now=null,next=null,yaw=.45,spin=0,el=.42,cut=.02,to=null,gather=calm?1:0,leave=0,drag=null,over=false,still=calm,seen=true,planes=192,scale=Math.min(devicePixelRatio||1,1.6),last=0,raf=0,settling=false,slow=0,since=0,mine=false;
 const mul=(a,b)=>{const o=new Float32Array(16);for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let k=0;k<4;k++)o[j*4+i]+=a[k*4+i]*b[j*4+k];return o};
 function frame(t){
  raf=0;const dt=Math.min(.05,(t-last)/1000||.016);
  if(last&&t-last<200&&!document.hidden&&document.hasFocus()){slow+=((t-last>30?1:0)-slow)*.04;if(slow>.6){slow=0;if(scale>1)scale=1;else if(planes>96)planes=96;else if(t-last>70&&!still)stop(true)}}   // a slow computer gets fewer pixels, then fewer slices, then no motion of its own
  last=t;if(!now)return;
  if(next){leave=Math.min(1,leave+dt/.38);if(leave===1||calm){now=next;next=null;leave=0;gather=calm?1:0;cut=.02;since=0}}else gather=Math.min(1,gather+dt/1.5);
  spin*=Math.exp(-dt*2.6);if(!drag)yaw+=(spin+(still?0:.32))*dt;
  const w=box.clientWidth,h=box.clientHeight,W=Math.round(w*scale),H=Math.round(h*scale);if(cv.width!==W||cv.height!==H){cv.width=W;cv.height=H}
  const roll=Math.max(0,Math.min(1,scrollY/Math.max(500,innerHeight*.8)));                                     // scrolling down tips the model toward you
  const goal=to!=null?to:still?.36:.36-.34*Math.cos((since+=gather>.95?dt:0)*.55);cut+=(goal-cut)*(calm&&to==null?1:1-Math.exp(-dt*(to!=null?9:3)));settling=Math.abs(goal-cut)>.002;
  const e=el+roll*.95,m=now.mm,r=Math.hypot(m[1],m[2])/2,R=Math.max(r,m[0]/2)*1.04,asp=w/h,f=3.4;
  // the corners of the cut stay inside the canvas at every angle, and so do the upper and lower rims of the model, seen from the resting height
  const H2=m[0]/2,B=Math.max(m[1],m[2])/2,c0=Math.cos(.42),s0=Math.sin(.42),rim=(y,z,d)=>f*(c0*y-s0*z)/(d-s0*y-c0*z);
  const ends=d=>[Math.max(rim(H2,B,d),rim(H2,-B,d)),-Math.min(rim(-H2,B,d),rim(-H2,-B,d))];
  let dist=Math.max(f*R/Math.min(1,asp*1.02)*.93,r*Math.hypot(f/asp,1)*1.02);while(ends(dist)[0]+ends(dist)[1]>1.96)dist*=1.01;
  const lift=Math.max(0,ends(dist)[1]-.98);     // the lower rim is nearer and needs more room
  const cy=Math.cos(yaw),sy=Math.sin(yaw),ce=Math.cos(e),se=Math.sin(e),n=dist*.3,z=dist*3;
  const Ry=[cy,0,-sy,0, 0,1,0,0, sy,0,cy,0, 0,0,0,1],Rx=[1,0,0,0, 0,ce,se,0, 0,-se,ce,0, 0,0,0,1],Tr=[1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,-dist,1],Pr=[f/asp,0,0,0, 0,f,0,0, 0,-lift,(z+n)/(n-z),-1, 0,0,2*z*n/(n-z),0];
  gl.viewport(0,0,W,H);gl.clearColor(0,0,0,0);gl.clear(gl.COLOR_BUFFER_BIT);
  gl.uniformMatrix4fv(U.M,false,mul(Pr,mul(Tr,mul(Rx,Ry))));gl.uniform3f(U.S,m[2],m[1],m[0]);
  const G=next?1-leave:gather,draw=(face,first,count)=>{const g=face?now.scan:now.model;gl.bindTexture(gl.TEXTURE_2D,face?now.b:now.a);gl.uniform4f(U.G,...g);gl.uniform1i(U.face,face);gl.drawArraysInstanced(gl.TRIANGLE_STRIP,0,4,count)};
  gl.uniform1f(U.N,planes);gl.uniform1f(U.flip,-1);gl.uniform1f(U.gather,G);gl.uniform1f(U.cut,cut);gl.uniform1f(U.up,1);gl.uniform1f(U.ghost,0);
  // what was cut away stays as a faint light. It is drawn first, so that it never veils the slice
  gl.uniform1f(U.up,-1);gl.uniform1f(U.flip,1);gl.blendColor(0,0,0,.07);gl.blendFunc(gl.CONSTANT_ALPHA,gl.ONE);draw(0,0,Math.min(planes,Math.ceil(planes*cut)+1));gl.blendFunc(gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
  gl.uniform1f(U.up,1);gl.uniform1f(U.flip,-1);draw(0,0,Math.min(planes,Math.ceil(planes*(1-cut))+1));if(cut>.03)draw(1,0,1);
  box.classList.add('live');wake()
 }
 const wake=()=>{if(!raf&&seen&&!document.hidden&&(!still||over||drag||next||settling||gather<1||Math.abs(spin)>.01))raf=requestAnimationFrame(frame)};
 const kick=()=>{if(!raf&&seen)raf=requestAnimationFrame(frame)};
 async function show(r,byHand){
  mine=mine||byHand;tabs.forEach(b=>b.setAttribute('aria-pressed',b.dataset.r===r));open.href=open.dataset.to.replace('*',r);open.querySelector('span').textContent=tabs.find(b=>b.dataset.r===r).textContent.toLowerCase();
  const id=show.id=(show.id||0)+1;try{const m=await load(r);if(id!==show.id)return;if(now&&now!==m){next=m;if(next&&leave===1)leave=0}else{now=m;next=null}kick()}catch(e){console.warn(e)}
 }
 tabs.forEach(b=>b.addEventListener('click',()=>show(b.dataset.r,true)));
 setInterval(()=>{if(mine||still||over||drag||!seen||document.hidden||!now)return;const i=tabs.findIndex(b=>b.dataset.r===now.r);show(tabs[(i+1)%tabs.length].dataset.r)},12000);
 cv.addEventListener('pointerdown',e=>{if(e.button)return;drag={x:e.clientX,y:e.clientY,t:e.timeStamp};cv.setPointerCapture(e.pointerId);spin=0;mine=true;box.classList.add('held');kick()});
 cv.addEventListener('pointermove',e=>{
  if(drag){const dx=e.clientX-drag.x,dy=e.clientY-drag.y,dt=Math.max(8,e.timeStamp-drag.t)/1000;yaw+=dx*.009;spin=Math.max(-7,Math.min(7,spin*.5+dx*.009/dt*.5));if(e.pointerType==='mouse')el=Math.max(.12,Math.min(1.2,el+dy*.005));drag={x:e.clientX,y:e.clientY,t:e.timeStamp}}
  else if(e.pointerType==='mouse'){const r=cv.getBoundingClientRect();over=true;to=Math.max(.02,Math.min(.97,((e.clientY-r.top)/r.height-.14)/.7))}
  kick()});
 const drop=()=>{drag=null;box.classList.remove('held')};cv.addEventListener('pointerup',drop);cv.addEventListener('pointercancel',drop);
 cv.addEventListener('pointerleave',()=>{over=false;to=null;since=0});
 // one button stops everything that moves by itself, on the cards too
 const stop=v=>{still=v;if(v)spin=0;document.documentElement.classList.toggle('still',v);pause.setAttribute('aria-pressed',v);pause.setAttribute('aria-label',v?'Play motion':'Pause motion');kick()};
 stop(calm);pause.addEventListener('click',()=>stop(!still));pause.hidden=false;
 new IntersectionObserver(l=>{seen=l[0].isIntersecting;last=0;wake()}).observe(box);document.addEventListener('visibilitychange',()=>{last=0;wake()});
 new ResizeObserver(kick).observe(box);addEventListener('scroll',()=>{if(still)kick()},{passive:true});
 cv.addEventListener('webglcontextlost',()=>box.classList.remove('live'));
 await show(tabs[0].dataset.r);
 (window.requestIdleCallback||setTimeout)(()=>tabs.slice(1,2).forEach(b=>load(b.dataset.r).catch(()=>{})));
 if(new URLSearchParams(location.search).has('test'))window.model={set:o=>{if('yaw'in o)yaw=o.yaw;if('cut'in o)to=o.cut;if('el'in o)el=o.el;gather=1;kick()},get s(){return{planes,scale,slow,now:now&&now.r,yaw,cut}}}
})().catch(e=>console.warn(e))
}
