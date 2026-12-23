/* Simulations FDTD de l'atelier 1, calculées en direct dans le navigateur (aucune dépendance).
   Unités de grille : dx = 1, c = 1, dt = S ; h = eta0*H. */
(function(){
"use strict";
const C={navy:'#0e4a56',blue:'#0e4a56',or:'#9b2c3f',ink:'#1b2733',mut:'#5c6b73',grid:'#e2e8ea',green:'#a37a24',grey:'#b6c3c7'};
const F='"Source Sans 3",Arial,sans-serif';

class Sim1D{
  constructor(n,S,g,d){this.n=n;this.S=S;this.g=g;this.d=d;this.k=0;this.E=new Float64Array(n);this.h=new Float64Array(n-1);}
  onde(f){for(let i=0;i<this.n;i++)this.E[i]=f(i);for(let i=0;i<this.n-1;i++)this.h[i]=-f(i+.5+this.S/2);}
  repos(f){for(let i=0;i<this.n;i++)this.E[i]=f(i);this.h.fill(0);}
  pas(){const{E,h,S,n}=this,m=(S-1)/(S+1),a0=E[0],a1=E[1],b0=E[n-1],b1=E[n-2];
    for(let i=0;i<n-1;i++)h[i]+=S*(E[i+1]-E[i]);
    for(let i=1;i<n-1;i++)E[i]+=S*(h[i]-h[i-1]);
    if(this.g==='PEC')E[0]=0;else if(this.g==='PMC')E[0]+=2*S*h[0];else E[0]=a1+m*(E[1]-a0);
    if(this.d==='PEC')E[n-1]=0;else if(this.d==='PMC')E[n-1]-=2*S*h[n-2];else E[n-1]=b1+m*(E[n-2]-b0);
    this.k++;}
}
class Sim2D{ // mode TMz ; bords = [gauche,droite,bas,haut]
  constructor(nx,ny,S,b){Object.assign(this,{nx,ny,S,b,k:0});this.E=new Float64Array(nx*ny);this.A=new Float64Array(nx*ny);
    this.hx=new Float64Array(nx*ny);this.hy=new Float64Array(nx*ny);}
  nappe(f,p){const{nx,ny,S}=this;for(let i=0;i<nx;i++)for(let j=0;j<ny;j++){const q=i*ny+j;
    this.E[q]=f(i)*p(j);this.hy[q]=i<nx-1?-f(i+.5+S/2)*p(j):0;}}
  pas(src){const{nx,ny,S,E,A,hx,hy,b}=this;A.set(E);
    for(let i=0;i<nx;i++)for(let j=0;j<ny;j++){const q=i*ny+j;
      if(j<ny-1)hx[q]-=S*(E[q+1]-E[q]); if(i<nx-1)hy[q]+=S*(E[q+ny]-E[q]);}
    for(let i=0;i<nx;i++)for(let j=0;j<ny;j++){const q=i*ny+j;
      const dx=i===0?2*hy[q]:i===nx-1?-2*hy[q-ny]:hy[q]-hy[q-ny];
      const dy=j===0?2*hx[q]:j===ny-1?-2*hx[q-1]:hx[q]-hx[q-1];
      E[q]+=S*(dx-dy);}
    if(src)src(this);
    const m=(S-1)/(S+1);
    const bord=(t,n,q0,pas,v)=>{if(t==='PMC')return;for(let r=0;r<n;r++){const q=q0+r*pas;E[q]=t==='PEC'?0:A[q+v]+m*(E[q+v]-A[q]);}};
    bord(b[2],nx,0,ny,1);bord(b[3],nx,ny-1,ny,-1);bord(b[0],ny,0,1,ny);bord(b[1],ny,(nx-1)*ny,1,-ny);
    this.k++;}
}
class SimTE{ // mode TEz périodique en y ; lame [i1,i2] ; m={type:'iso'|'abs'|'ani',eps,s,t:[xx,yy,xy]}
  constructor(nx,ny,S,i1,i2,m,tour){Object.assign(this,{nx,ny,S,i1,i2,m,k:0});const Z=()=>new Float64Array(nx*ny);
    this.ex=Z();this.E=Z();this.hz=Z();this.dx=Z();this.dy=Z();this.ani=m.type==='ani';
    const w=i=>i<i1||i>i2?0:(i===i1||i===i2?.5:1),W=i=>i>=i1&&i<i2?1:0;this.c=[];this.K=[];
    for(let i=0;i<nx;i++){const f=(p)=>{const e=1+p*(m.eps-1),q=p*(m.s||0)*S/(2*e);return[(1-q)/(1+q),S/e/(1+q)];};this.c.push([...f(W(i)),...f(w(i))]);
      const g=p=>{const[a,b,c]=this.ani?m.t:[1,1,0],A=1+p*(a-1),B=1+p*(b-1),C=p*c,D=A*B-C*C;return[B/D,A/D,-C/D];};this.K.push([g(W(i))[0],g(w(i))[1],g(w(i))[2]]);}
    const n=30,a=u=>u<n?Math.exp(-.6*S*((n-u)/n)**3):1;this.ax=[];this.ay=[];
    for(let i=0;i<nx;i++)this.ax.push([a(Math.min(i,nx-1-i)),a(Math.min(i+.5,nx-1.5-i))]);
    for(let j=0;j<ny;j++)this.ay.push(tour?[a(Math.min(j,ny-j)),a(Math.min(j+.5,ny-.5-j))]:[1,1]);}
  pas(i0,f,p){const{nx,ny,S,ex,E,hz,dx,dy,c,K,ax,ay,ani,k}=this;
    for(let i=0;i<nx-1;i++)for(let j=0;j<ny;j++){const q=i*ny+j,u=j===ny-1?q+1-ny:q+1;hz[q]=(hz[q]+S*(ex[u]-ex[q]-E[q+ny]+E[q]))*ax[i][1]*ay[j][1];}
    for(let j=0;j<ny;j++)hz[(i0-1)*ny+j]+=S*p(j)*f(k);
    const fe=f(k+.5+.5/S);
    for(let i=1;i<nx-1;i++)for(let j=0;j<ny;j++){const q=i*ny+j,b=j?q-1:q+ny-1,a1=ax[i][1]*ay[j][0],a2=ax[i][0]*ay[j][1],cx=hz[q]-hz[b],cy=-(hz[q]-hz[q-ny]);
      if(ani){dx[q]=(dx[q]+S*cx)*a1;dy[q]=(dy[q]+S*cy+(i===i0?S*p(j)*fe:0))*a2;}
      else{ex[q]=(c[i][0]*ex[q]+c[i][1]*cx)*a1;E[q]=(c[i][2]*E[q]+c[i][3]*cy+(i===i0?S*p(j)*fe:0))*a2;}}
    if(ani)for(let i=1;i<nx-1;i++)for(let j=0;j<ny;j++){const q=i*ny+j,b=j?q-1:q+ny-1,h=j===ny-1?q+1-ny:q+1;
      ex[q]=K[i][0]*dx[q]+.25*(K[i][2]*(dy[q]+dy[b])+K[i+1][2]*(dy[q+ny]+dy[b+ny]));
      E[q]=K[i][1]*dy[q]+.25*K[i][2]*(dx[q]+dx[h]+dx[q-ny]+dx[h-ny]);}
    this.k++;}
}
const kdx=(N,S)=>2*Math.asin(Math.min(1,Math.sin(Math.PI*S/N)/S));
const vp=(N,S)=>(2*Math.PI/N)/kdx(N,S), vg=(N,S)=>Math.cos(kdx(N,S)/2)/Math.cos(Math.PI*S/N);
window.FDTD={Sim1D,Sim2D,SimTE,vp,vg};

/* ---------- interface ---------- */
const el=(t,c,p,h)=>{const e=document.createElement(t);if(c)e.className=c;if(h!=null)e.innerHTML=h;if(p)p.appendChild(e);return e;};
const fr=(x,n)=>x.toFixed(n).replace('.',',').replace('-','−');
function cadre(root,w,h){
  root.classList.add('demo');
  const cv=el('canvas','',root),k=2;cv.width=w*k;cv.height=h*k;cv.style.width=w+'px';cv.style.height=h+'px';
  const x=cv.getContext('2d');x.scale(k,k);x.lineJoin='round';
  const p=el('div','panneau',root);
  const u={cv,x,w,h,p,joue:true,
    curseur(nom,a,b,s,v,f,cb){const l=el('label','cur',p),o=el('span','',l,nom+' <b>'+f(v)+'</b>'),i=el('input','',l);
      Object.assign(i,{type:'range',min:a,max:b,step:s});i.value=v;i.setAttribute('aria-label',nom.replace(/<[^>]+>/g,''));
      i.oninput=()=>{o.innerHTML=nom+' <b>'+f(+i.value)+'</b>';cb(+i.value);};i.onchange=()=>i.blur();return i;},
    choix(nom,opts,v,cb){const d=el('div','choix',p);el('span','',d,nom);const g=el('div','seg',d);
      opts.forEach(([k,t])=>{const b=el('button',k===v?'on':'',g,t);b.type='button';b.setAttribute('aria-pressed',k===v);b.dataset.v=k;
        b.onclick=()=>{[...g.children].forEach(q=>{q.classList.toggle('on',q===b);q.setAttribute('aria-pressed',q===b);});cb(k);b.blur();};});},
    boutons(rejoue){const d=el('div','bts',p),a=el('button','prim',d,'Pause'),b=el('button','',d,'Relancer');
      u.bascule=()=>{u.joue=!u.joue;a.textContent=u.joue?'Pause':'Lecture';a.blur();};
      u.relance=()=>{rejoue();if(!u.joue)u.bascule();b.blur();};a.onclick=u.bascule;b.onclick=u.relance;},
    lecture(){return el('div','lect',p);}};
  return u;
}
function axes(x,b,o){ // b={x,y,w,h}, o={x0,x1,y0,y1,xt,yt,xl,yl}
  const X=v=>b.x+(v-o.x0)/(o.x1-o.x0)*b.w,Y=v=>b.y+b.h-(v-o.y0)/(o.y1-o.y0)*b.h;
  x.font='15px '+F;x.lineWidth=1;x.strokeStyle=C.grid;x.fillStyle=C.mut;
  x.textAlign='center';x.textBaseline='top';
  o.xt.forEach(v=>{x.beginPath();x.moveTo(X(v),b.y);x.lineTo(X(v),b.y+b.h);x.stroke();x.fillText(o.xf?o.xf(v):v,X(v),b.y+b.h+6);});
  x.textAlign='right';x.textBaseline='middle';
  o.yt.forEach(v=>{x.beginPath();x.moveTo(b.x,Y(v));x.lineTo(b.x+b.w,Y(v));x.stroke();x.fillText(o.yf?o.yf(v):String(v).replace('.',',').replace('-','−'),b.x-7,Y(v));});
  x.fillStyle=C.ink;x.font='16px '+F;x.textAlign='center';x.textBaseline='top';x.fillText(o.xl||'',b.x+b.w/2,b.y+b.h+27);
  if(o.yl){x.textAlign='left';x.textBaseline='bottom';x.fillText(o.yl,b.x,b.y-8);}
  return{X,Y,b};
}
function ligne(x,A,n,fx,fy,col,lw,dash){x.save();x.beginPath();x.rect(A.b.x,A.b.y,A.b.w,A.b.h);x.clip();
  x.strokeStyle=col;x.lineWidth=lw||2.5;x.setLineDash(dash||[]);x.beginPath();
  for(let i=0;i<n;i++){let y=A.Y(fy(i));if(!isFinite(y))y=0;y=Math.max(-1e4,Math.min(1e4,y));i?x.lineTo(A.X(fx(i)),y):x.moveTo(A.X(fx(i)),y);}x.stroke();x.restore();}
function legende(x,px,py,L){x.font='16px '+F;x.textBaseline='middle';x.textAlign='left';
  L.forEach(([t,c,d])=>{x.strokeStyle=c;x.lineWidth=3;x.setLineDash(d||[]);x.beginPath();x.moveTo(px,py);x.lineTo(px+30,py);x.stroke();x.setLineDash([]);
    x.fillStyle=C.ink;x.fillText(t,px+38,py);px+=x.measureText(t).width+66;});}
function vide(u){u.x.clearRect(0,0,u.w,u.h);}
const gauss=(c,w)=>i=>Math.exp(-(((i-c)/w)**2));
const pct=v=>fr(100*v,Math.abs(v)<.01?2:1)+' %';

/* ---------- surface 3D ---------- */
const PAL=[[-1,[9,54,64]],[-.5,[72,136,150]],[-.12,[203,222,226]],[0,[239,243,244]],[.12,[241,214,219]],[.5,[199,94,112]],[1,[148,36,60]]],NUIT=[[-1,[5,30,37]],[-.5,[8,42,50]],[-.12,[15,60,70]],[0,[22,80,93]],[.12,[52,118,132]],[.5,[150,190,197]],[1,[242,247,248]]],LUT=[];(function(){const s=PAL;
  for(let k=0;k<=200;k++){const t=k/100-1;let a=0;while(a<s.length-2&&t>s[a+1][0])a++;const f=(t-s[a][0])/(s[a+1][0]-s[a][0]);LUT.push(s[a][1].map((v,i)=>v+f*(s[a+1][1][i]-v)));}})();
const teinte=(v,l)=>{const c=LUT[Math.round((Math.max(-1,Math.min(1,v))+1)*100)];return'rgb('+(c[0]*l|0)+','+(c[1]*l|0)+','+(c[2]*l|0)+')';};
const GL=(function(){ // rendu WebGL2 partagé ; null si indisponible
  let c,g,pr,u={},bi,bv,bg,ib,dim='',ni=0;
  try{c=document.createElement('canvas');g=c.getContext('webgl2',{alpha:true,antialias:true,premultipliedAlpha:true});}catch(e){}
  if(!g)return null;
  const S=(t,q)=>{const h=g.createShader(t);g.shaderSource(h,q);g.compileShader(h);if(!g.getShaderParameter(h,g.COMPILE_STATUS))throw g.getShaderInfoLog(h);return h;};
  try{pr=g.createProgram();
  g.attachShader(pr,S(g.VERTEX_SHADER,`#version 300 es
  in vec2 ij;in float v;in vec2 gr;uniform vec4 r;uniform vec4 m;uniform vec2 o;uniform vec3 d;out float V;out vec2 P;out vec3 N;
  void main(){vec2 q=ij-.5*(m.xy-1.);float a=q.x*r.x-q.y*r.y,w=q.x*r.y+q.y*r.x;
    vec2 s=vec2(o.x+a*d.x,o.y+(w*r.w-v*d.y*r.z)*d.x);
    gl_Position=vec4(2.*s.x/m.z-1.,1.-2.*s.y/m.w,-(w*r.z+v*d.y*r.w)/d.z,1.);V=v;P=ij;N=vec3(-gr*d.y,1.);}`));
  g.attachShader(pr,S(g.FRAGMENT_SHADER,`#version 300 es
  precision highp float;in float V;in vec2 P;in vec3 N;out vec4 C;uniform vec3 k[7];
  void main(){float t[7]=float[7](-1.,-.5,-.12,0.,.12,.5,1.);float x=clamp(V,-1.,1.);vec3 c=k[0];
    for(int i=0;i<6;i++)c=mix(c,k[i+1],clamp((x-t[i])/(t[i+1]-t[i]),0.,1.));
    vec3 n=normalize(N*vec3(.45,.45,1.));float l=dot(n,normalize(vec3(.55,-.45,1.)));c*=.6+.5*l;
    vec2 q=P/10.,f=abs(fract(q-.5)-.5)/max(fwidth(q),1e-5);float b=1.-clamp(min(f.x,f.y)-.3,0.,1.);
    C=vec4(mix(min(c,1.),vec3(.07,.24,.28),.2*b),1.);}`));
  g.linkProgram(pr);if(!g.getProgramParameter(pr,g.LINK_STATUS))throw g.getProgramInfoLog(pr);}catch(e){console.warn('WebGL2 indisponible, rendu simplifié',e);return null;}
  g.useProgram(pr);['r','m','o','d','k'].forEach(n=>u[n]=g.getUniformLocation(pr,n));[bi,bv,bg,ib]=[0,0,0,0].map(()=>g.createBuffer());
  const at=(n,b,k,data,us)=>{const l=g.getAttribLocation(pr,n);g.bindBuffer(g.ARRAY_BUFFER,b);if(data)g.bufferData(g.ARRAY_BUFFER,data,us);g.enableVertexAttribArray(l);g.vertexAttribPointer(l,k,g.FLOAT,false,0,0);};
  let perdu=false;c.addEventListener('webglcontextlost',()=>{perdu=true;});
  return{c,ok:()=>!perdu,dessine(E,nx,ny,zs,q){
    if(c.width!==q.w*q.res||c.height!==q.h*q.res){c.width=q.w*q.res;c.height=q.h*q.res;}
    const n=nx*ny,V=new Float32Array(n),G=new Float32Array(2*n);
    for(let i=0;i<n;i++)V[i]=Math.max(-1.6,Math.min(1.6,E[i]/zs));
    for(let i=0;i<nx;i++)for(let j=0;j<ny;j++){const k=i*ny+j,a=Math.max(0,i-1),b=Math.min(nx-1,i+1),e=Math.max(0,j-1),f=Math.min(ny-1,j+1);
      G[2*k]=(V[b*ny+j]-V[a*ny+j])/(b-a);G[2*k+1]=(V[i*ny+f]-V[i*ny+e])/(f-e);}
    if(dim!==nx+'x'+ny){dim=nx+'x'+ny;const I=new Float32Array(2*n),T=new Uint32Array(6*(nx-1)*(ny-1));let t=0;
      for(let i=0;i<nx;i++)for(let j=0;j<ny;j++){const k=i*ny+j;I[2*k]=i;I[2*k+1]=j;if(i<nx-1&&j<ny-1){T.set([k,k+1,k+ny,k+1,k+ny+1,k+ny],t);t+=6;}}
      at('ij',bi,2,I,g.STATIC_DRAW);g.bindBuffer(g.ELEMENT_ARRAY_BUFFER,ib);g.bufferData(g.ELEMENT_ARRAY_BUFFER,T,g.STATIC_DRAW);ni=t;}
    at('v',bv,1,V,g.DYNAMIC_DRAW);at('gr',bg,2,G,g.DYNAMIC_DRAW);
    g.viewport(0,0,c.width,c.height);g.enable(g.DEPTH_TEST);g.clearColor(0,0,0,0);g.clear(g.COLOR_BUFFER_BIT|g.DEPTH_BUFFER_BIT);
    g.uniform4f(u.r,q.ca,q.sa,q.ce,q.se);g.uniform4f(u.m,nx,ny,q.w,q.h);g.uniform2f(u.o,q.ox,q.oy);g.uniform3f(u.d,q.e,q.H,2*Math.max(nx,ny)+2*q.H);
    g.uniform3fv(u.k,new Float32Array((q.pal||PAL).flatMap(z=>z[1].map(y=>y/255))));g.drawElements(g.TRIANGLES,ni,g.UNSIGNED_INT,0);}};
})();
class Vue3D{
  constructor(u,b){this.u=u;this.b=b;this.az=-.5;this.elv=.52;let p=null;const c=u.cv;c.style.touchAction='none';c.style.cursor='grab';
    c.onpointerdown=e=>{p=[e.clientX,e.clientY];c.setPointerCapture(e.pointerId);c.style.cursor='grabbing';};
    c.onpointermove=e=>{if(!p)return;this.az+=(e.clientX-p[0])*.008;this.elv=Math.max(.2,Math.min(1.45,this.elv+(e.clientY-p[1])*.006));p=[e.clientX,e.clientY];this.sale=true;};
    c.onpointerup=c.onpointercancel=()=>{p=null;c.style.cursor='grab';};}
  dessine(s,zs,amp,pal,res){const{x}=this.u,b=this.b,{nx,ny,E}=s,ca=Math.cos(this.az),sa=Math.sin(this.az),se=Math.sin(this.elv),ce=Math.cos(this.elv);
    const L=Math.max(nx,ny),H=.3*L*amp,U=nx*Math.abs(ca)+ny*Math.abs(sa),Wd=(nx*Math.abs(sa)+ny*Math.abs(ca))*se,e=Math.min(b.w*.95/U,b.h*.95/(Wd+1.7*H*ce)),st=2,ox=b.x+b.w/2,oy=b.y+b.h/2+.42*H*ce*e;
    const P=(i,j,v)=>{const a=i-(nx-1)/2,c=j-(ny-1)/2,u=a*ca-c*sa,w=a*sa+c*ca;return[ox+u*e,oy+(w*se-v*H*ce)*e];};this.P=P;
    if(GL&&GL.ok()){GL.dessine(E,nx,ny,zs,{w:b.w,h:b.h,ca,sa,ce,se,ox:ox-b.x,oy:oy-b.y,e,H,pal,res:res||2});x.drawImage(GL.c,b.x,b.y,b.w,b.h);}else{
    const mi=Math.floor((nx-1)/st),mj=Math.floor((ny-1)/st),V=(a,c)=>Math.max(-1.6,Math.min(1.6,E[a*st*ny+c*st]/zs));
    const pt=[],va=[];for(let a=0;a<=mi;a++)for(let c=0;c<=mj;c++){const v=V(a,c);va.push(v);pt.push(P(a*st,c*st,v));}
    const W=mj+1;x.lineWidth=.7;
    for(let q=0;q<mi;q++){const a=sa>0?q:mi-1-q;for(let r=0;r<mj;r++){const c=ca>0?r:mj-1-r,k=a*W+c,
      A=pt[k],B=pt[k+1],D=pt[k+W],G=pt[k+W+1],v=(va[k]+va[k+1]+va[k+W]+va[k+W+1])/4,
      gx=(va[k+W]-va[k])*H/st,gy=(va[k+1]-va[k])*H/st,l=1-.18*Math.min(1,Math.hypot(gx,gy));
      x.fillStyle=x.strokeStyle=teinte(v,l);x.beginPath();x.moveTo(A[0],A[1]);x.lineTo(B[0],B[1]);x.lineTo(G[0],G[1]);x.lineTo(D[0],D[1]);x.closePath();x.fill();x.stroke();}}
    }
    if(pal)return;x.fillStyle=C.ink;x.font='italic 19px '+F;x.textAlign='center';x.textBaseline='middle';
    const jx=ca>0?ny+7:-8,ix=sa>0?nx+7:-8;let p=P(nx/2,jx,0);x.fillText('x',p[0],p[1]);p=P(ix,ny/2,0);x.fillText('y',p[0],p[1]);}
  carte(s,zs){const{x}=this.u,b=this.b,{nx,ny,E}=s,im=x.createImageData(nx,ny);
    for(let i=0;i<nx;i++)for(let j=0;j<ny;j++){const c=LUT[Math.round((Math.max(-1,Math.min(1,E[i*ny+j]/zs))+1)*100)],q=4*((ny-1-j)*nx+i);im.data[q]=c[0];im.data[q+1]=c[1];im.data[q+2]=c[2];im.data[q+3]=255;}
    const t=this.t||(this.t=document.createElement('canvas'));t.width=nx;t.height=ny;t.getContext('2d').putImageData(im,0,0);
    const e=Math.min((b.w-40)/nx,(b.h-50)/ny),w=nx*e,h=ny*e,X=b.x+(b.w-w)/2,Y=b.y+10;this.P=(i,j)=>[X+i*e,Y+h-j*e];x.imageSmoothingEnabled=true;x.drawImage(t,X,Y,w,h);x.strokeStyle=C.mut;x.lineWidth=1;x.strokeRect(X,Y,w,h);
    x.fillStyle=C.ink;x.font='italic 19px '+F;x.textAlign='center';x.textBaseline='middle';x.fillText('x',X+w/2,Y+h+18);x.fillText('y',X-18,Y+h/2);}
}

/* ---------- démonstrations ---------- */
const D={};
D.taylor=root=>{const u=cadre(root,880,550),{x}=u;let lh=-.4;
  const f=t=>Math.sin(t)*Math.exp(-.3*t),d=t=>(Math.cos(t)-.3*Math.sin(t))*Math.exp(-.3*t),x0=1;
  const ap=h=>[(f(x0+h)-f(x0))/h,(f(x0)-f(x0-h))/h,(f(x0+h)-f(x0-h))/(2*h)];
  const cur=u.curseur('Pas <i>h</i> =',-12,0,.05,lh,v=>fr(10**v,Math.max(1,Math.min(3,Math.ceil(-v)+1)))==='0,000'||v<-2?(10**v).toExponential(0).replace('-','−'):fr(10**v,3),v=>{lh=v;trace();});
  const o=u.lecture();
  function trace(){const h=10**lh,a=ap(h),ex=d(x0);vide(u);
    const A=axes(x,{x:48,y:44,w:370,h:435},{x0:-.2,x1:3.2,y0:-.4,y1:1,xt:[0,1,2,3],yt:[0,.5,1],xl:'x',yl:'Quatre pentes au point x = 1'});
    ligne(x,A,120,i=>-.2+i*3.4/119,i=>f(-.2+i*3.4/119),C.grey,4);
    [[ex,C.ink,[2,5],2.5],[a[0],C.or],[a[1],C.green],[a[2],C.blue]].forEach(([p,c,ds,l])=>ligne(x,A,2,i=>i?2.3:-.2,i=>f(x0)+p*((i?2.3:-.2)-x0),c,l||2.2,ds));
    x.fillStyle=C.navy;[x0,x0-h,x0+h].forEach(t=>{x.beginPath();x.arc(A.X(t),A.Y(f(t)),5.5,0,7);x.fill();});
    const B=axes(x,{x:505,y:44,w:360,h:435},{x0:-12,x1:0,y0:-13,y1:0,xt:[-12,-9,-6,-3,0],yt:[-12,-9,-6,-3,0],xf:v=>'10'+sup(v),yf:v=>'10'+sup(v),xl:'pas h',yl:'Erreur absolue'});
    [[0,C.or],[2,C.blue]].forEach(([k,c])=>ligne(x,B,240,i=>-12+i*.05,i=>Math.log10(Math.abs(ap(10**(-12+i*.05))[k]-ex)+1e-14),c,2));
    x.strokeStyle=C.navy;x.setLineDash([5,4]);x.beginPath();x.moveTo(B.X(lh),44);x.lineTo(B.X(lh),479);x.stroke();x.setLineDash([]);
    legende(x,60,536,[['exacte',C.ink,[2,5]],['avant',C.or],['arrière',C.green],['centrée',C.blue]]);
    const g=v=>Math.abs(v-ex).toExponential(1).replace('.',',').replace('-','−');
    o.innerHTML='Erreurs<table><tr><td>avant<td>'+g(a[0])+'<tr><td>arrière<td>'+g(a[1])+'<tr><td>centrée<td>'+g(a[2])+'</table>';}
  trace();return{};};
const sup=v=>String(v).replace(/[-0-9]/g,c=>({'-':'⁻'}[c]||'⁰¹²³⁴⁵⁶⁷⁸⁹'[+c]));

D.chaleur=root=>{const u=cadre(root,880,550),{x}=u,n=161;let r=.4,T,k;
  const v=()=>{let a=0,b=0;for(let i=0;i<n;i++){a+=T[i]*(i-80)**2;b+=T[i];}return a/b;};let v0;
  const init=()=>{T=Float64Array.from({length:n},(_,i)=>gauss(80,6)(i));k=0;v0=v();};
  u.curseur('<i>r</i> = DΔt/Δx² =',.1,.6,.01,r,q=>fr(q,2),q=>{r=q;init();});
  u.boutons(init);const o=u.lecture();init();
  return{image(){for(let q=0;q<3&&k<600;q++){const A=T.slice();for(let i=1;i<n-1;i++)T[i]=A[i]+r*(A[i+1]-2*A[i]+A[i-1]);k++;if(Math.abs(T[80])>1e6){k=600;}}},
    trace(){vide(u);const A=axes(x,{x:56,y:44,w:800,h:435},{x0:0,x1:160,y0:-.5,y1:1.2,xt:[0,40,80,120,160],yt:[-.5,0,.5,1],xl:'cellule i',yl:'Température T'});
      ligne(x,A,n,i=>i,i=>gauss(80,6)(i),C.grey,3);ligne(x,A,n,i=>i,i=>T[i],C.or,3);legende(x,60,536,[['état initial',C.grey],['état au pas n',C.or]]);
      const inst=r>.5;o.innerHTML='Pas n = <b>'+k+'</b><br>'+(inst?'<em>r > 0,5 : instable</em><br>Facteur du mode en dents de scie : 1 − 4r = <b>'+fr(1-4*r,2)+'</b>':'Variance mesurée : <b>'+fr(v(),1)+'</b><br>Prévue, σ₀² + 2rn : <b>'+fr(v0+2*r*k,1)+'</b>');}};};

function demo1d(root,bords){const u=cadre(root,880,550),{x}=u,n=401;let S=.9,mode='droite',g='MUR',d=bords?'PEC':'MUR',s;
  const init=()=>{s=new Sim1D(n,S,g,d);const c=mode==='droite'?100:200,f=gauss(c,14);mode==='droite'?s.onde(f):s.repos(f);};
  if(bords){const B=[['PEC','PEC'],['PMC','PMC'],['MUR','Mur']];u.choix('Bord gauche',B,g,v=>{g=v;init();});u.choix('Bord droit',B,d,v=>{d=v;init();});}
  else{u.curseur('Nombre de Courant <i>S</i> =',.3,1.04,.01,S,v=>fr(v,2),v=>{S=v;init();});
    u.choix('Départ',[['droite','Vers +x'],['repos','Au repos']],mode,v=>{mode=v;init();});}
  u.boutons(init);const o=u.lecture();init();
  return{sim:()=>s,image(){for(let q=0;q<3;q++)if(s.k<3000)s.pas();if(s.k*S>(bords?1300:520))init();},
    trace(){vide(u);const L=bords?2.1:1.5,A=axes(x,bords?{x:56,y:44,w:800,h:435}:{x:56,y:34,w:800,h:470},{x0:0,x1:400,y0:-L,y1:L,xt:[0,100,200,300,400],yt:bords?[-2,-1,0,1,2]:[-1.5,-1,-.5,0,.5,1,1.5],xl:'position x / Δx',yl:bords?'Amplitude':'Ez'});
      if(bords){x.font='bold 17px '+F;x.textBaseline='top';x.fillStyle=C.navy;x.textAlign='left';x.fillText(g==='MUR'?'Mur':g,A.X(0)+8,52);x.textAlign='right';x.fillText(d==='MUR'?'Mur':d,A.X(400)-8,52);}
      if(bords){ligne(x,A,n,i=>i,i=>s.E[i],C.navy,3.2);ligne(x,A,n-1,i=>i+.5,i=>s.h[i],C.or,2.6,[8,5]);legende(x,60,536,[['Ez',C.navy],['η₀ Hy',C.or,[8,5]]]);}
      else ligne(x,A,n,i=>i,i=>Math.max(-1.5,Math.min(1.5,s.E[i])),C.navy,3.6);
      let m=0;for(const v of s.E)m=Math.max(m,Math.abs(v));
      o.innerHTML='Pas n = <b>'+s.k+'</b><br>Distance c·t = <b>'+Math.round(s.k*S)+' Δx</b><br>max |Ez| = <b>'+(m>1e3?m.toExponential(1).replace('.',','):fr(m,3))+'</b>'+(S>1?'<br><em>S > 1 : instable</em>':S===1?'<br>S = 1 : propagation exacte':'');}};}
D.propagation=r=>demo1d(r,false);D.bords=r=>demo1d(r,true);

D.paquet=root=>{const u=cadre(root,880,550),{x}=u,n=1001;let N=10,S=.5,s;const x0=170,w=50,d=600;
  const f=q=>Math.exp(-(((q-x0)/w)**2))*Math.cos(2*Math.PI*(q-x0)/N);let arr=0;
  const init=()=>{s=new Sim1D(n,S,'MUR','MUR');s.onde(f);arr=0;};
  u.curseur('Cellules par λ : <i>N</i> =',5,40,1,N,v=>v,v=>{N=v;init();});u.curseur('Nombre de Courant <i>S</i> =',.3,1,.05,S,v=>fr(v,2),v=>{S=v;init();});
  u.boutons(init);const o=u.lecture();init();
  const centre=()=>{let a=0,b=0;for(let i=0;i<n;i++){const e=s.E[i]**2;a+=e*i;b+=e;}return a/b;};
  return{image(){if(s.k*S<d){for(let q=0;q<Math.round(3/S)&&s.k*S<d;q++)s.pas();}else if(++arr>150)init();},
    trace(){vide(u);const X=s.k*S,c=x0+X,a=Math.max(0,Math.min(n-1-300,c-190));
      const G=axes(x,{x:56,y:44,w:800,h:150},{x0:0,x1:1000,y0:-1.1,y1:1.1,xt:[0,200,400,600,800,1000],yt:[-1,0,1],xl:'',yl:'Toute la grille'});
      const env=(A,l)=>{[1,-1].forEach(g=>ligne(x,A,n,i=>i,i=>g*Math.exp(-(((i-c)/w)**2)),C.or,l,[6,4]));};
      x.fillStyle='rgba(14,74,86,.08)';x.fillRect(G.X(a),44,G.X(a+300)-G.X(a),150);
      ligne(x,G,n,i=>i,i=>s.E[i],C.navy,1.4);env(G,2);
      const A=axes(x,{x:56,y:262,w:800,h:220},{x0:a,x1:a+300,y0:-1.1,y1:1.1,xt:[0,1,2,3].map(q=>Math.round(a+q*100)),yt:[-1,0,1],xl:'position x / Δx',yl:'Zoom autour du paquet'});
      ligne(x,A,n,i=>i,i=>s.E[i],C.navy,2);env(A,3);
      legende(x,60,538,[['onde sur la grille',C.navy],['enveloppe physique, vitesse c',C.or,[6,4]]]);
      const lag=c-centre();
      o.innerHTML='Temps physique : <b>'+s.k+' pas</b><br>Retard mesuré : <b>'+fr(lag,1)+' Δx</b><br>Prévu : <b>'+fr(X*(1-vg(N,S)),1)+' Δx</b><table><tr><td>1 − ṽ<sub>p</sub>/c<td>'+pct(1-vp(N,S))+'<tr><td>1 − ṽ<sub>g</sub>/c<td>'+pct(1-vg(N,S))+'</table>';},sim:()=>s};};

D.nappe=root=>{const u=cadre(root,880,556),{x}=u,nx=141,ny=101,S=.7;let front='inf',dr='MUR',lat='PMC',vue='tapis',s;
  const V=new Vue3D(u,{x:0,y:0,w:880,h:358});
  const init=()=>{s=new Sim2D(nx,ny,S,['MUR',dr,lat,lat]);s.nappe(gauss(28,7),front==='inf'?()=>1:gauss(50,13));};
  u.choix('Front',[['inf','Infini en y'],['fini','Largeur finie']],front,v=>{front=v;init();});
  const B=[['PEC','PEC'],['PMC','PMC'],['MUR','Mur']];
  u.choix('Bord droit',B,dr,v=>{dr=v;init();});u.choix('Bords latéraux',B,lat,v=>{lat=v;init();});
  u.choix('Vue',[['tapis','Tapis 3D'],['carte','Carte']],vue,v=>{vue=v;V.sale=true;});
  u.boutons(init);const o=u.lecture();init();
  return{sim:()=>s,image(){s.pas();if(s.k*S>(dr==='MUR'?135:235))init();},
    trace(){vide(u);vue==='tapis'?V.dessine(s,1,.72):V.carte(s,1);
      const A=axes(x,{x:56,y:374,w:800,h:132},{x0:0,x1:nx-1,y0:-1.15,y1:1.15,xt:[0,35,70,105,140],yt:[-1,0,1],xl:'coupe au milieu : x / Δx',yl:''}),m=(ny-1)/2;
      ligne(x,A,nx,i=>i,i=>s.E[i*ny+m],C.navy,2.6);
      o.innerHTML='Pas n = <b>'+s.k+'</b>, S = 0,7<br>Glisser la souris pour tourner la vue.';}};};

D.cylindre=root=>{const u=cadre(root,880,556),{x}=u,M=141,c=70,S=.7;let src='sin',N=14,b='MUR',vue='tapis',s,pic;
  const V=new Vue3D(u,{x:0,y:0,w:880,h:358});V.elv=.6;
  const init=()=>{s=new Sim2D(M,M,S,[b,b,b,b]);pic=.12;};
  const g=k=>src==='sin'?Math.min(1,k/50)*Math.sin(2*Math.PI*S*k/N):.55*Math.exp(-(((k-26)/9)**2));
  u.choix('Source',[['sin','Sinusoïde'],['imp','Impulsion']],src,v=>{src=v;init();});
  u.curseur('Cellules par λ : <i>N</i> =',5,24,1,N,v=>v,v=>{N=v;init();});
  u.choix('Bords',[['MUR','Mur'],['PEC','PEC'],['PMC','PMC']],b,v=>{b=v;init();});
  u.choix('Vue',[['tapis','Tapis 3D'],['carte','Carte']],vue,v=>{vue=v;V.sale=true;});
  u.boutons(init);const o=u.lecture();init();
  const p=q=>q.E[c*M+c]+=g(q.k);
  return{sim:()=>s,image(){s.pas(p);if(s.k>(src==='sin'?900:260))init();},
    trace(){let m=.05;for(let i=c+12;i<c+22;i++)m=Math.max(m,Math.abs(s.E[i*M+c]));pic=Math.max(m,pic*.985);const z=pic*1.6;
      vide(u);vue==='tapis'?V.dessine(s,z,.62):V.carte(s,z);
      const A=axes(x,{x:56,y:374,w:800,h:132},{x0:-70,x1:70,y0:-1.15,y1:1.15,xt:[-70,-35,0,35,70],yt:[-1,0,1],xl:'coupe par la source : ρ / Δx',yl:''});
      ligne(x,A,M,i=>i-c,i=>s.E[i*M+c]/z,C.navy,2.4);
      if(src==='sin'&&b==='MUR'){const k=pic*Math.sqrt(16)/z;[1,-1].forEach(q=>[1,-1].forEach(t=>ligne(x,A,64,i=>t*(6+i),i=>q*k/Math.sqrt(6+i),C.or,2,[6,4])));}
      o.innerHTML='Pas n = <b>'+s.k+'</b>, S = 0,7<br>'+(src==='sin'?(b==='MUR'?'Tirets : enveloppe en 1/√ρ':'Les bords réfléchissent : ondes stationnaires'):'Derrière le front, le champ ne revient pas aussitôt à zéro.');}};};

D.couverture=root=>{root.classList.add('couv');const k=1.5,w=760,h=640,cv=el('canvas','',root);cv.width=w*k;cv.height=h*k;cv.style.width=w+'px';cv.style.height=h+'px';const x=cv.getContext('2d');x.scale(k,k);
  const M=131,c=65,s=new Sim2D(M,M,.7,['MUR','MUR','MUR','MUR']),V=new Vue3D({cv,x},{x:0,y:0,w,h});V.az=-.72;V.elv=.78;cv.style.cursor='default';cv.style.pointerEvents='none';
  const p=q=>q.E[c*M+c]+=Math.min(1,q.k/60)*Math.sin(2*Math.PI*.7*q.k/20);for(let q=0;q<170;q++)s.pas(p);let n=0,T=0;
  const o={sim:()=>s,toujours:!matchMedia('(prefers-reduced-motion:reduce)').matches,image(){s.pas(p);},trace(){if(!o.toujours&&n>0)return;const t=performance.now();x.clearRect(0,0,w,h);V.dessine(s,.62,.5,NUIT,1.5);
    if(++n<=8){T+=performance.now()-t;if(n===8&&T/8>28)o.toujours=false;}}};return o;}; // figée si la machine est lente
const lame=ani=>root=>{const u=cadre(root,880,556),{x}=u,nx=250,ny=130,S=.7,N=24,i0=42,i1=100;let mil=ani?'ani':'iso',src=ani?'sin':'gau',fr_=ani?'fa':'na',vue=ani?'carte':'tapis',eps=4,ls=0,th=45,d=ani?70:40,s,R,T,mr,mt;
  const V=new Vue3D(u,{x:0,y:0,w:880,h:418});V.az=-.28;V.elv=.72;
  const tens=()=>{const q=th*Math.PI/180,c=Math.cos(q),z=Math.sin(q);return[5*c*c+2*z*z,5*z*z+2*c*c,3*c*z];};
  const init=()=>{s=new SimTE(nx,ny,S,i1,i1+d,{type:mil,eps,s:mil==='abs'?10**ls*376.73*1e-3:0,t:tens()},fr_==='fa');R=[];T=[];mr=0;mt=0;};
  const g=k=>src==='sin'?(k<100?Math.sin(Math.PI*Math.max(0,k)/200)**2:1)*Math.sin(2*Math.PI*S*k/N):Math.exp(-(((S*k-24)/8)**2));
  const p=j=>fr_==='na'?1:Math.exp(-(((j-(mil==='ani'?48:65))/15)**2));
  const L={},maj=()=>{L.e.parentNode.style.display=mil==='iso'?'':'none';if(mil==='abs')eps=4;else eps=+L.e.value;L.s.parentNode.style.display=mil==='abs'?'':'none';L.t.parentNode.style.display=mil==='ani'?'':'none';V.sale=true;init();};
  u.choix('Lame',[['iso','Isotrope'],['abs','Absorbante'],['ani','Anisotrope']],mil,v=>{mil=v;maj();});
  u.choix('Signal',[['gau','Gaussienne'],['sin','Sinusoïde']],src,v=>{src=v;init();});
  u.choix('Front',[['na','Nappe'],['fa','Faisceau']],fr_,v=>{fr_=v;init();});
  L.e=u.curseur('Permittivité ε<sub>r</sub> =',1,9,.5,eps,v=>fr(v,1),v=>{eps=v;init();});
  L.s=u.curseur('Conductivité σ =',-2,1.6,.1,ls,v=>fr(10**v,10**v<1?2:1)+' S/m',v=>{ls=v;init();});
  L.t=u.curseur('Angle des axes θ =',0,90,5,th,v=>v+'°',v=>{th=v;init();});
  L.d=u.curseur('Épaisseur <i>d</i> =',10,90,1,d,v=>v+' Δx',v=>{d=v;init();});u.p.classList.add('serre');
  u.choix('Vue',[['tapis','Relief 3D'],['carte','Carte']],vue,v=>{vue=v;V.sale=true;});
  u.boutons(init);const o=u.lecture();maj();const P0=Math.round(2*N/S),jm=ny>>1;
  return{sim:()=>s,image(){for(let q=0;q<2;q++){s.pas(i0,g,p);const a=s.E[37*ny+jm],b=s.E[212*ny+jm];R.push(a*a);T.push(b*b);if(R.length>P0){R.shift();T.shift();}if(Math.abs(a)>Math.abs(mr))mr=a;mt=Math.max(mt,b);}if(s.k>(src==='sin'?2400:760+4*d))init();},
    trace(){vide(u);const z=src==='sin'?1.5:1.05;vue==='tapis'?V.dessine(s,z,.42):V.carte(s,z);
      x.strokeStyle=C.ink;x.lineWidth=1.6;x.setLineDash([7,5]);x.beginPath();const c=[[i1,0],[i1+d,0],[i1+d,ny-1],[i1,ny-1]].map(q=>V.P(q[0],q[1],0));c.forEach((q,k)=>k?x.lineTo(...q):x.moveTo(...q));x.closePath();x.stroke();x.setLineDash([]);
      const A={x:56,y:436,w:800,h:70},X=v=>A.x+v/nx*A.w;x.fillStyle='#e9f0f1';x.fillRect(X(i1),A.y,X(i1+d)-X(i1),A.h);
      const jc=fr_==='fa'&&mil==='ani'?48:jm,B=axes(x,A,{x0:0,x1:nx,y0:-1.7,y1:1.7,xt:[0,i1,i1+d,nx],yt:[-1,0,1],xl:'coupe de Ey dans l’axe du faisceau incident : x / Δx',yl:''});
      ligne(x,B,nx,i=>i,i=>s.E[i*ny+jc],C.navy,2.4);
      const n=Math.sqrt(eps),t=tens(),m=q=>2*q.reduce((a,b)=>a+b,0)/Math.max(1,q.length);let h='';
      if(mil==='ani'&&fr_==='fa')h='Déviation prévue : α = <b>'+fr(Math.atan(t[2]/t[0])*180/Math.PI,1)+'°</b><br>Décalage prévu : <b>'+fr(d*t[2]/t[0],1)+' Δx</b>';
      else if(fr_==='fa')h='Le faisceau traverse sans être dévié.';
      else if(src==='gau')h='1<sup>er</sup> écho : <b>'+(Math.abs(mr)<.02?'…':fr(mr,2))+'</b><br>1<sup>re</sup> transmission : <b>'+(mt<.02?'…':fr(mt,2))+'</b>';
      else if(s.k<700)h='Régime transitoire…';else{const r=m(R),q=m(T);h='R = <b>'+fr(r,2)+'</b> &nbsp; T = <b>'+fr(q,2)+'</b><br>A = 1 − R − T = <b>'+fr(Math.abs(1-r-q)<.02?0:1-r-q,2)+'</b>';}
      o.innerHTML=h;}};};
D.lame=lame(false);D.lameani=lame(true);
/* ---------- 3D : projection commune ---------- */
const orth=(o)=>{const ca=Math.cos(o.az),sa=Math.sin(o.az),ce=Math.cos(o.el),se=Math.sin(o.el);return{p:(x,y,z)=>[o.X+o.R*(-x*sa+y*ca),o.Y-o.R*(z*ce-(x*ca+y*sa)*se)],d:(x,y,z)=>(x*ca+y*sa)*ce+z*se};};
const tourne=(cv,o)=>{let p=null;cv.style.touchAction='none';cv.style.cursor='grab';cv.onpointerdown=e=>{p=[e.clientX,e.clientY];cv.setPointerCapture(e.pointerId);cv.style.cursor='grabbing';};
  cv.onpointermove=e=>{if(!p)return;o.az-=(e.clientX-p[0])*.008;o.el=Math.max(-1.3,Math.min(1.3,o.el+(e.clientY-p[1])*.006));p=[e.clientX,e.clientY];};cv.onpointerup=cv.onpointercancel=()=>{p=null;cv.style.cursor='grab';};};
D.yee=root=>{const u=cadre(root,880,556),{x}=u,o={az:33*Math.PI/180,el:.42,X:430,Y:290,R:330};let mo='T',bo='0',t=0;tourne(u.cv,o);
  u.choix('Montrer',[['T','E et H'],['E','E seul'],['H','H seul']],mo,v=>{mo=v;});
  u.choix('Contour',[['0','Aucun'],['F','Faraday'],['A','Ampère']],bo,v=>{bo=v;if(v!=='0'){o.X=v==='A'?380:430;}else o.X=430;});
  u.boutons(()=>{o.az=33*Math.PI/180;o.el=.42;});const L=u.lecture(),b='#9b2c3f',n='#0e4a56';
  const ar=(q,c,w,h)=>{const[p,r]=q,a=Math.hypot(r[0]-p[0],r[1]-p[1]);x.strokeStyle=x.fillStyle=c;x.lineWidth=w;if(a<14){x.beginPath();x.arc(r[0],r[1],9,0,7);x.lineWidth=2.5;x.stroke();x.beginPath();x.arc(r[0],r[1],3.5,0,7);x.fill();return;}const U=(r[0]-p[0])/a,V=(r[1]-p[1])/a;h=Math.min(h,a*.6);x.beginPath();x.moveTo(...p);x.lineTo(r[0]-U*h*.8,r[1]-V*h*.8);x.stroke();x.beginPath();x.moveTo(r[0],r[1]);x.lineTo(r[0]-U*h-V*h*.42,r[1]-V*h+U*h*.42);x.lineTo(r[0]-U*h+V*h*.42,r[1]-V*h-U*h*.42);x.fill();};
  const cote=(a,e,v,k)=>{let p=e[0]-a[0],q=e[1]-a[1],n=Math.hypot(p,q);if(n<14)return[k,-k*.7];const s=(-q*v[0]+p*v[1])>=0?1:-1;return[-q/n*k*s,p/n*k*s];};
  return{sim:()=>({t}),image(){t+=.03;},trace(){vide(u);const{p,d}=orth(o),Q=(a)=>p(a[0]-.5,a[1]-.5,a[2]-.5),vu=(ax,s)=>{const v=[0,0,0];v[ax]=s?1:-1;return d(...v)>0;};
    const faces=[];for(let ax=0;ax<3;ax++)for(const s of[0,1])faces.push([ax,s]);
    faces.forEach(([ax,s])=>{if(!vu(ax,s))return;const f=[[0,0],[1,0],[1,1],[0,1]].map(q=>{const v=[...q];v.splice(ax,0,s);return Q(v);});x.beginPath();f.forEach((q,k)=>k?x.lineTo(...q):x.moveTo(...q));x.closePath();x.fillStyle=['#e6eef0','#dae6e8','#f3f7f8'][ax];x.fill();});
    const its=[];for(let ax=0;ax<3;ax++)for(const s of[0,1])for(const r of[0,1]){const at=z=>{const v=[s,r];v.splice(ax,0,z);return v;},o1=[0,1,2].filter(q=>q!==ax),cache=!vu(o1[0],s)&&!vu(o1[1],r);its.push({ax,s,r,at,cache});}
    its.forEach(i=>{x.strokeStyle=i.cache?'#a9bec3':'#7f9aa1';x.lineWidth=1.4;x.setLineDash(i.cache?[6,6]:[]);x.beginPath();x.moveTo(...Q(i.at(0)));x.lineTo(...Q(i.at(1)));x.stroke();x.setLineDash([]);});
    const estF=i=>i.ax===1&&i.s===1||i.ax===2&&i.s===1; // arêtes de la face x = i+1
    x.font='700 21px '+F;x.textAlign='center';x.textBaseline='middle';
    if(mo!=='H')its.sort((a,c)=>c.cache-a.cache).forEach(i=>{let c=i.cache?'#a9c1c6':n;if(bo==='F'&&!estF(i)||bo==='A'&&!(i.ax===2&&i.s===1&&i.r===1))c='#cfdcdf';ar([Q(i.at(.31)),Q(i.at(.69))],c,i.cache?3:4.6,17);
      if(c===n){const m=Q(i.at(.5)),v=cote(Q(i.at(.31)),Q(i.at(.69)),[m[0]-o.X,m[1]-o.Y],23);x.fillText('E',m[0]+v[0]-4,m[1]+v[1]);x.font='700 14px '+F;x.fillText('xyz'[i.ax],m[0]+v[0]+8,m[1]+v[1]+7);x.font='700 21px '+F;}});
    const H=(c0,ax,c,lab)=>{const a=[...c0],e=[...c0];a[ax]-=.17;e[ax]+=.17;ar([Q(a),Q(e)],c,5,18);const m=Q(c0);x.fillStyle=c;x.beginPath();x.arc(...m,5.5,0,7);x.fill();if(lab){const v=cote(Q(a),Q(e),[0,-1],23);x.fillText('H',m[0]+v[0]-4,m[1]+v[1]);x.font='700 14px '+F;x.fillText('xyz'[ax],m[0]+v[0]+9,m[1]+v[1]+7);x.font='700 21px '+F;}};
    if(mo!=='E')faces.sort((a,c)=>vu(...a)-vu(...c)).forEach(([ax,s])=>{const c0=[.5,.5,.5];c0[ax]=s;const v=vu(ax,s);let c=v?b:'#e0bcc3';if(bo==='F'&&!(ax===0&&s===1)||bo==='A')c='#ecd5d9';H(c0,ax,c,c===b);});
    const tour=(pts,c)=>{const q=pts.map(Q);x.strokeStyle=c;x.lineWidth=2;x.setLineDash([9,6]);x.lineDashOffset=-t*60;x.beginPath();q.forEach((z,k)=>k?x.lineTo(...z):x.moveTo(...z));x.closePath();x.stroke();x.setLineDash([]);};
    if(bo==='F')tour([[1,.1,.1],[1,.9,.1],[1,.9,.9],[1,.1,.9]],n);
    if(bo==='A'){tour([[.5,.5,.5],[1.5,.5,.5],[1.5,1.5,.5],[.5,1.5,.5]],b);H([.5,1,.5],0+1,b,true);H([1.5,1,.5],1,b,true);H([1,.5,.5],0,b,true);H([1,1.5,.5],0,b,true);}
    x.font='17px '+F;x.fillStyle=C.mut;[[[0,0,0],'(i, j, k)'],[[1,0,0],'(i+1, j, k)'],[[0,1,0],'(i, j+1, k)'],[[0,0,1],'(i, j, k+1)']].forEach(([a,l])=>{const m=Q(a),v=[m[0]-o.X,m[1]-o.Y],g=Math.hypot(...v)||1;x.beginPath();x.arc(...m,a[0]+a[1]+a[2]?4.5:6.5,0,7);x.fillStyle=a[0]+a[1]+a[2]?C.mut:C.ink;x.fill();if(bo!=='A'||g<30)g<75?x.fillText(l,m[0]+40,m[1]-13):x.fillText(l,m[0]+v[0]/g*46,m[1]+v[1]/g*22);});
    x.font='italic 20px '+F;[[1,0,0,'x'],[0,1,0,'y'],[0,0,1,'z']].forEach(([a,e,f,l])=>{const s=p(0,0,0),q=p(a*.17,e*.17,f*.17),X=60+q[0]-s[0],Y=500+q[1]-s[1];ar([[60,500],[X,Y]],C.ink,2,11);x.fillText(l,60+(q[0]-s[0])*1.3,500+(q[1]-s[1])*1.3);});
    L.innerHTML=bo==='F'?'Quatre <b>E</b> tournent autour de H<sub>x</sub> : loi de Faraday sur une face.':bo==='A'?'Quatre <b>H</b> tournent autour de E<sub>z</sub>. Deux appartiennent aux cellules voisines : loi d’Ampère.':'<b>E</b> au milieu des arêtes, <b>H</b> au centre des faces.<br>Faire glisser pour tourner.';}};};
class Sim3D{constructor(N,S,genre,bord){Object.assign(this,{N,S,genre,bord,k:0});const Z=()=>new Float32Array(N*N*N);this.a=N*N;this.ez=Z();this.A=Z();if(genre==='em'){this.ex=Z();this.ey=Z();this.hx=Z();this.hy=Z();this.hz=Z();this.Ax=Z();this.Ay=Z();}else this.v=Z();}
  mur(F,A,axes){const{N,a,S}=this,m=(S-1)/(S+1),st=[a,N,1];for(const d of axes){const s=st[d],o=st.filter((_,k)=>k!==d);for(const[b,w]of[[0,s],[(N-1)*s,-s]])for(let p=0;p<N;p++)for(let q=0;q<N;q++){const i=b+p*o[0]+q*o[1];F[i]=this.bord==='PEC'?0:A[i+w]+m*(F[i+w]-A[i]);}}}
  pas(f){const{N,a,S,ez}=this,n=N-1,c=(N>>1)*(a+N+1);this.A.set(ez);
    if(this.genre==='sc'){const v=this.v,q=S*S;for(let i=1;i<n;i++)for(let j=1;j<n;j++){let p=i*a+j*N+1;for(let k=1;k<n;k++,p++)v[p]+=q*(ez[p+a]+ez[p-a]+ez[p+N]+ez[p-N]+ez[p+1]+ez[p-1]-6*ez[p]);}
      for(let i=1;i<n;i++)for(let j=1;j<n;j++){let p=i*a+j*N+1;for(let k=1;k<n;k++,p++)ez[p]+=v[p];}ez[c]+=f(this.k);this.mur(ez,this.A,[0,1,2]);}
    else{const{ex,ey,hx,hy,hz}=this;this.Ax.set(ex);this.Ay.set(ey);
      for(let i=0;i<n;i++)for(let j=0;j<n;j++){let p=i*a+j*N;for(let k=0;k<n;k++,p++){hx[p]+=S*(ey[p+1]-ey[p]-ez[p+N]+ez[p]);hy[p]+=S*(ez[p+a]-ez[p]-ex[p+1]+ex[p]);hz[p]+=S*(ex[p+N]-ex[p]-ey[p+a]+ey[p]);}}
      for(let i=0;i<n;i++)for(let j=0;j<n;j++){let p=i*a+j*N;for(let k=0;k<n;k++,p++){if(j&&k)ex[p]+=S*(hz[p]-hz[p-N]-hy[p]+hy[p-1]);if(i&&k)ey[p]+=S*(hx[p]-hx[p-1]-hz[p]+hz[p-a]);if(i&&j)ez[p]+=S*(hy[p]-hy[p-a]-hx[p]+hx[p-N]);}}
      ez[c]+=f(this.k);this.mur(ex,this.Ax,[1,2]);this.mur(ey,this.Ay,[0,2]);this.mur(ez,this.A,[0,1]);}
    this.k++;}}
window.FDTD.Sim3D=Sim3D;
D.sphere=root=>{const u=cadre(root,880,556),{x}=u,N=61,c=30,S=.5,o={az:.62,el:.42,X:440,Y:184,R:200};let g='em',src='sin',b='MUR',co='r',s,pic,ralenti=0;tourne(u.cv,o);
  const init=()=>{s=new Sim3D(N,S,g,b);pic=.02;};u.p.classList.add('serre','fin');
  u.choix('Onde',[['em','Maxwell (dipôle)'],['sc','Scalaire (son)']],g,v=>{g=v;init();});u.choix('Signal',[['sin','Sinusoïde'],['imp','Impulsion']],src,v=>{src=v;init();});
  u.choix('Faces du cube',[['MUR','Ouvertes (Mur)'],['PEC','Métal (PEC)']],b,v=>{b=v;init();});u.choix('Couleurs',[['b','Champ brut'],['r','Champ × r']],co,v=>{co=v;});
  u.boutons(init);const L=u.lecture();init();const f=k=>src==='sin'?Math.min(1,k/30)*Math.sin(2*Math.PI*S*k/12):Math.exp(-(((k-16)/6)**2))*(k-16)/6;
  const tx=[0,1,2].map(()=>{const q=document.createElement('canvas');q.width=q.height=N;return q;});
  return{sim:()=>s,image(){s.pas(f);if(s.k>(src==='sin'?420:b==='PEC'?320:140))init();},trace(){const E=s.ez,a=N*N;let m=0;for(let r=9;r<14;r++)m=Math.max(m,Math.abs(E[(c+r)*a+c*N+c])*r);pic=Math.max(m,pic*.99,1e-4);
    tx.forEach((cv,ax)=>{const X=cv.getContext('2d'),im=X.createImageData(N,N);for(let p=0;p<N;p++)for(let q=0;q<N;q++){const i=ax===0?c*a+p*N+q:ax===1?p*a+c*N+q:p*a+q*N+c,r=Math.max(3,Math.hypot(p-c,q-c)),v=Math.max(-1,Math.min(1,E[i]*(co==='r'?r:9)/(pic*1.15))),k=4*(q*N+p),l=LUT[Math.round((v+1)*100)];im.data[k]=l[0];im.data[k+1]=l[1];im.data[k+2]=l[2];im.data[k+3]=238;}X.putImageData(im,0,0);});
    vide(u);const{p,d}=orth(o),h=.5,ar=[];for(let ax=0;ax<3;ax++)for(const e of[-h,h])for(const w of[-h,h]){const at=z=>{const v=[e,w];v.splice(ax,0,z);return v;};ar.push([at(-h),at(h),d(...at(0))]);}
    const lig=q=>{x.strokeStyle='#8fb0b7';x.lineWidth=1.3;x.beginPath();x.moveTo(...p(...q[0]));x.lineTo(...p(...q[1]));x.stroke();};ar.filter(q=>q[2]<0).forEach(lig);
    const qs=[];for(let ax=0;ax<3;ax++)for(const e of[0,1])for(const w of[0,1]){const at=(P,Q)=>{const v=[P,Q];v.splice(ax,0,0);return v;};qs.push({ax,e,w,at,z:d(...at(e?h/2:-h/2,w?h/2:-h/2))});}
    x.imageSmoothingEnabled=true;qs.sort((A,B)=>A.z-B.z).forEach(({ax,e,w,at})=>{const O=p(...at(-h,-h)),U=p(...at(h,-h)),W=p(...at(-h,h));x.save();const x0=e?c+.5:0,y0=w?c+.5:0;x.transform((U[0]-O[0])/N,(U[1]-O[1])/N,(W[0]-O[0])/N,(W[1]-O[1])/N,O[0],O[1]);x.drawImage(tx[ax],x0,y0,c+.5,c+.5,x0,y0,c+.5,c+.5);x.restore();});
    ar.filter(q=>q[2]>=0).forEach(lig);const ct=(s.k-(src==='sin'?0:4))*S;if(ct>2&&ct<c){x.strokeStyle='#a37a24';x.lineWidth=2;x.setLineDash([7,6]);x.beginPath();x.arc(o.X,o.Y,ct/N*o.R*1,0,7);x.stroke();x.setLineDash([]);}
    x.font='italic 19px '+F;x.fillStyle=C.mut;x.textAlign='center';x.textBaseline='middle';[[.6,-.5,-.5,'x'],[-.5,.6,-.5,'y'],[-.5,-.5,.6,'z']].forEach(q=>x.fillText(q[3],...p(q[0],q[1],q[2])));
    const A=axes(x,{x:56,y:384,w:800,h:122},{x0:0,x1:30,y0:-1.15,y1:1.15,xt:[0,10,20,30],yt:[-1,0,1],xl:'coupe selon x, depuis la source : r / Δx',yl:''});ligne(x,A,28,i=>2+i,i=>Math.max(-1.1,Math.min(1.1,E[(c+2+i)*a+c*N+c]*8/pic)),C.navy,2.4);
    if(src==='sin'&&b==='MUR')[1,-1].forEach(q=>ligne(x,A,23,i=>7+i,i=>q*8/(7+i),'#a37a24',2,[6,4]));
    L.innerHTML=b==='PEC'?'Le cube est une cavité : l’onde revient et interfère.':g==='em'?'Fronts sphériques, mais rien le long de <b>z</b>, l’axe du courant.':'Même intensité dans toutes les directions.';L.innerHTML+='<br>Pas n = <b>'+s.k+'</b>.'+(src==='sin'&&b==='MUR'?' Tirets : enveloppe en 1/<i>r</i>.':' Cercle : <i>r = ct</i>.');}};};
/* ---------- chapitre 3 : signaux, injection, spectre ---------- */
D.signaux=root=>{const u=cadre(root,880,556),{x}=u;let ty='g',fm=20,f0=10,t=0;const q=Math.sqrt(Math.log(10))/Math.PI;
  u.choix('Signal',[['g','Gaussienne'],['d','Dérivée']],ty,v=>maj(v));const d2=u.p.lastChild.querySelector('.seg');
  [['m','Modulée'],['s','Sinusoïde']].forEach(([k,n])=>{const b=el('button','',d2,n);b.type='button';b.onclick=()=>maj(k);});d2.style.flexWrap='wrap';[...d2.children].forEach((b,i)=>{b.style.flex='1 0 45%';b.onclick=()=>maj('gdms'[i]);});
  const L1=u.curseur('Fréquence à 10 % : <i>f</i><sub>max</sub> =',4,30,1,fm,v=>v+' GHz',v=>{fm=v;}),L2=u.curseur('Porteuse <i>f</i><sub>0</sub> =',2,25,1,f0,v=>v+' GHz',v=>{f0=v;});
  function maj(k){ty=k;[...d2.children].forEach((b,i)=>b.classList.toggle('on','gdms'[i]===k));L1.parentNode.style.display=k==='s'?'none':'';L2.parentNode.style.display=k==='m'||k==='s'?'':'none';}
  const o=u.lecture();maj('g');
  return{sim:()=>({ty}),trace(){vide(u);const tau=q/fm*(ty==='m'?3:1),T=ty==='s'?1:Math.max(.12,4.5*tau),g=s=>{const v=s/tau,e=Math.exp(-v*v);return ty==='g'?e:ty==='d'?-Math.sqrt(2*Math.E)*v*e:ty==='m'?e*Math.sin(2*Math.PI*f0*s):(s<-T*.5?Math.sin(Math.PI*(s+T)/T)**2:1)*Math.sin(2*Math.PI*f0*s);};
    const A=axes(x,{x:56,y:40,w:800,h:190},{x0:-T*1000,x1:T*1000,y0:-1.1,y1:1.1,xt:[-T*1000,-T*500,0,T*500,T*1000],xf:v=>Math.round(v),yt:[-1,0,1],xl:'temps, en picosecondes',yl:'g(t)'});ligne(x,A,900,i=>(-T+2*T*i/899)*1000,i=>g(-T+2*T*i/899),C.navy,2.8);
    const n=600,F=[];let m=0;for(let k=0;k<=140;k++){const f=35*k/140;let r=0,i=0;for(let p=0;p<n;p++){const s=-T+2*T*p/(n-1),v=g(s);r+=v*Math.cos(2*Math.PI*f*s);i+=v*Math.sin(2*Math.PI*f*s);}F.push(Math.hypot(r,i));m=Math.max(m,F[k]);}
    const S=axes(x,{x:56,y:310,w:800,h:190},{x0:0,x1:35,y0:0,y1:1.08,xt:[0,5,10,15,20,25,30,35],yt:[0,.1,.5,1],xl:'fréquence, en GHz',yl:'module du spectre'});ligne(x,S,141,k=>35*k/140,k=>F[k]/m,C.or,3);x.strokeStyle=C.green;x.setLineDash([6,5]);x.lineWidth=1.6;x.beginPath();x.moveTo(S.X(0),S.Y(.1));x.lineTo(S.X(35),S.Y(.1));x.stroke();x.setLineDash([]);
    o.innerHTML={g:'τ = <b>'+fr(tau*1000,1)+' ps</b>. Plus l’impulsion est brève, plus la bande est large.',d:'Rien à fréquence nulle : pas de charge résiduelle.',m:'Une bande étroite autour de <b>'+f0+' GHz</b>.',s:'Une seule fréquence. La montée douce évite d’en exciter d’autres.'}[ty];}};};
D.injection=root=>{const u=cadre(root,880,556),{x}=u,N=401,i0=130,S=.5,R=['Dure : on impose E','Souple : on ajoute un courant','D’un seul côté : champ total, champ diffusé'];let s,mir=true;
  const g=n=>Math.exp(-(((n-90)/26)**2)),init=()=>{s=[0,1,2].map(()=>({E:new Float64Array(N),H:new Float64Array(N-1)}));s.k=0;};
  u.choix('À droite',[['m','Miroir'],['o','Ouvert']],'m',v=>{mir=v==='m';init();});u.boutons(init);const o=u.lecture();init();
  return{sim:()=>s,image(){for(let p=0;p<3;p++){s.forEach((q,t)=>{const{E,H}=q,a=E[0],b=E[1],c=E[N-1],d=E[N-2],m=(S-1)/(S+1);for(let i=0;i<N-1;i++)H[i]+=S*(E[i+1]-E[i]);if(t===2)H[i0-1]-=S*g(s.k);for(let i=1;i<N-1;i++)E[i]+=S*(H[i]-H[i-1]);
      if(t===0)E[i0]=g(s.k);else if(t===1)E[i0]+=2*S*g(s.k);else E[i0]+=S*g(s.k+.5+.5/S);E[0]=b+m*(E[1]-a);if(!mir)E[N-1]=d+m*(E[N-2]-c);else E[N-1]=0;});s.k++;}if(s.k>1500)init();},
    trace(){vide(u);s.forEach((q,t)=>{const A=axes(x,{x:56,y:34+t*176,w:800,h:122},{x0:0,x1:400,y0:-1.25,y1:1.25,xt:t===2?[0,i0,400]:[],xf:v=>v===i0?'source':v,yt:[-1,0,1],xl:t===2?'position x / Δx':'',yl:''});
      x.fillStyle='rgba(155,44,63,.07)';if(t===2)x.fillRect(A.X(0),34+t*176,A.X(i0)-A.X(0),122);x.strokeStyle=C.or;x.lineWidth=2;x.setLineDash([6,5]);x.beginPath();x.moveTo(A.X(i0),34+t*176);x.lineTo(A.X(i0),156+t*176);x.stroke();x.setLineDash([]);if(mir){x.fillStyle=C.navy;x.fillRect(A.X(400),34+t*176,9,122);}
      ligne(x,A,N,i=>i,i=>q.E[i],C.navy,2.8);x.font='600 18px '+F;x.fillStyle=C.ink;x.textAlign='left';x.textBaseline='alphabetic';x.fillText(R[t],62,26+t*176);});
      o.innerHTML='Pas n = <b>'+s.k+'</b><br>'+(s.k<330?'Les deux premières émettent des deux côtés.':mir?'L’onde revient du miroir : la source dure la renvoie, les deux autres la laissent passer.':'Bord ouvert : rien ne revient.');}};};
D.spectre=root=>{const u=cadre(root,880,556),{x}=u,h=.25e-3,c0=299792458,S=.9,i0=50,i1=120,NF=81,fmx=20;let er=4,sg=.5,d=10,s;const e0=8.8541878e-12,E0=376.73,tau=Math.sqrt(Math.log(10))/(Math.PI*20e9),dt=S*h/c0;
  const g=n=>Math.exp(-(((n*dt-4.5*tau)/tau)**2));
  const init=()=>{const e=Math.round(d*1e-3/h),n=i1+e+90,ca=[],cb=[];for(let i=0;i<n;i++){const w=i<i1||i>i1+e?0:i===i1||i===i1+e?.5:1,ep=1+w*(er-1),p=w*sg*dt/(2*e0*ep);ca.push((1-p)/(1+p));cb.push(S/ep/(1+p));}
    s={e,n,ca,cb,E:new Float64Array(n),H:new Float64Array(n-1),k:0,I:[],R:[],T:[]};for(let f=0;f<NF;f++){s.I.push([0,0]);s.R.push([0,0]);s.T.push([0,0]);}
    s.th=[];for(let q=0;q<=240;q++){const f=Math.max(1e3,q/240*fmx*1e9),w=2*Math.PI*f;let nn=[er,-sg/(w*e0)];const r=Math.hypot(...nn),a=Math.sqrt((r+nn[0])/2),b=-Math.sqrt((r-nn[0])/2);const ph=[w*a*d*1e-3/c0,w*b*d*1e-3/c0],co=[Math.cos(ph[0])*Math.cosh(ph[1]),-Math.sin(ph[0])*Math.sinh(ph[1])],si=[Math.sin(ph[0])*Math.cosh(ph[1]),Math.cos(ph[0])*Math.sinh(ph[1])],js=[-si[1],si[0]],B=cd(js,[a,b]),Cc=cm(js,[a,b]),D_=[2*co[0]+B[0]+Cc[0],2*co[1]+B[1]+Cc[1]],rr=cd([B[0]-Cc[0],B[1]-Cc[1]],D_),tt=cd([2,0],D_),R=Math.hypot(...rr)**2,T=Math.hypot(...tt)**2;s.th.push([R,T,1-R-T]);}};
  u.p.classList.add('serre');u.curseur('Permittivité ε<sub>r</sub> =',1,9,.5,er,v=>fr(v,1),v=>{er=v;init();});u.curseur('Conductivité σ =',0,4,.1,sg,v=>fr(v,1)+' S/m',v=>{sg=v;init();});u.curseur('Épaisseur <i>d</i> =',2,20,1,d,v=>v+' mm',v=>{d=v;init();});
  u.boutons(init);const o=u.lecture();init();const add=(A,v)=>{if(Math.abs(v)<1e-9)return;for(let f=0;f<NF;f++){const w=2*Math.PI*f/(NF-1)*fmx*1e9*s.k*dt;A[f][0]+=v*Math.cos(w);A[f][1]-=v*Math.sin(w);}};
  return{sim:()=>s,image(){for(let p=0;p<6&&s.k<4200;p++){const{E,H,n,ca,cb}=s,m=(S-1)/(S+1),a=E[0],b=E[1],c=E[n-1],q=E[n-2];for(let i=0;i<n-1;i++)H[i]+=S*(E[i+1]-E[i]);H[i0-1]-=S*g(s.k);for(let i=1;i<n-1;i++)E[i]=ca[i]*E[i]+cb[i]*(H[i]-H[i-1]);E[i0]+=S*g(s.k+.5+.5/S);E[0]=b+m*(E[1]-a);E[n-1]=q+m*(E[n-2]-c);
      add(s.I,g(s.k));add(s.R,E[20]);add(s.T,E[n-20]);s.k++;}},
    trace(){vide(u);const A=axes(x,{x:56,y:30,w:800,h:110},{x0:0,x1:s.n-1,y0:-1.15,y1:1.15,xt:[],yt:[-1,0,1],xl:'',yl:'champ dans l’espace'});x.fillStyle='rgba(14,74,86,.12)';x.fillRect(A.X(i1),30,A.X(i1+s.e)-A.X(i1),110);ligne(x,A,s.n,i=>i,i=>s.E[i],C.navy,2.6);
      const B=axes(x,{x:56,y:196,w:800,h:300},{x0:0,x1:fmx,y0:0,y1:1.02,xt:[0,2.5,5,7.5,10,12.5,15,17.5,20],xf:v=>String(v).replace('.',','),yt:[0,.25,.5,.75,1],xl:'fréquence, en GHz',yl:'fraction de la puissance'}),co=[C.or,C.navy,C.green],P=(a,f)=>a[f][0]**2+a[f][1]**2;
      for(let q=0;q<3;q++)ligne(x,B,241,i=>i/240*fmx,i=>s.th[i][q],'#1b2733',1.3,[6,5]);let em=0;
      const v=f=>{const i=P(s.I,f)||1e-30,r=P(s.R,f)/i,t=P(s.T,f)/i;return[r,t,1-r-t];};if(s.k>300)for(let q=0;q<3;q++)ligne(x,B,NF,f=>f/(NF-1)*fmx,f=>Math.max(0,Math.min(1.02,v(f)[q])),co[q],3);
      if(s.k>300)for(let f=0;f<NF;f++){const w=v(f),t=s.th[f*3];for(let q=0;q<3;q++)em=Math.max(em,Math.abs(w[q]-t[q]));}
      legende(x,60,546,[['R',co[0]],['T',co[1]],['A',co[2]],['analytique','#1b2733',[6,5]]]);
      o.innerHTML='Pas n = <b>'+s.k+'</b><br>'+(s.k>300?'Écart maximal à l’analytique : <b>'+fr(em,3)+'</b>':'L’impulsion arrive…')+'<br>Les courbes se construisent pendant que les échos sortent.';}};};
/* polarisation le long de z : états de Jones analytiques */
const cx=(r,i)=>[r,i],cm=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],cj=f=>[Math.cos(f),Math.sin(f)],cd=(a,b)=>{const d=b[0]*b[0]+b[1]*b[1];return[(a[0]*b[0]+a[1]*b[1])/d,(a[1]*b[0]-a[0]*b[1])/d];};
const inst=(a,f)=>[a[0][0]*Math.cos(f)-a[0][1]*Math.sin(f),a[1][0]*Math.cos(f)-a[1][1]*Math.sin(f)]; // Re(a e^{jf})
const rang=(x,o,etat,t,opt)=>{ // o={x,y,L,R,z1,z2,sens,B}
  const P=(u,ex,ey)=>[o.x+u*o.L+ex*o.R*.5,o.y-ey*o.R+ex*o.R*.3],pl=(pts,c,w,d,f)=>{x.beginPath();pts.forEach((p,k)=>k?x.lineTo(p[0],p[1]):x.moveTo(p[0],p[1]));if(d)x.setLineDash(d);if(f){x.closePath();x.fillStyle=f;x.fill();}if(c){x.strokeStyle=c;x.lineWidth=w;x.stroke();}x.setLineDash([]);};
  const q=1.12,Q=[[-q,-q],[q,-q],[q,q],[-q,q]];
  if(o.z2>o.z1){pl([P(o.z1,-q,-q),P(o.z2,-q,-q),P(o.z2,q,-q),P(o.z2,q,q),P(o.z2,-q,q),P(o.z1,-q,q)],null,0,0,'#eef4f5');[o.z1,o.z2].forEach(z=>pl([...Q,Q[0]].map(p=>P(z,...p)),'#8fb0b7',1.2));}
  pl([P(-.02,0,0),P(1.02,0,0)],C.mut,1.2);
  const N=opt.n||12,ph=u=>t-2*Math.PI*N*u*o.sens,n=240;
  opt.courbes.forEach(cv=>{const pts=[];for(let k=0;k<=n;k++){const u=k/n,v=inst(cv.a(u),ph(u));pts.push(P(u,...v));}
    if(cv.fl){x.strokeStyle=cv.c;x.globalAlpha=.5;x.lineWidth=1.1;x.beginPath();for(let k=0;k<=n;k+=2){const u=k/n,a=P(u,0,0);x.moveTo(...a);x.lineTo(...pts[k]);}x.stroke();x.globalAlpha=1;}
    pl(pts,cv.c,cv.w||2);});
  if(opt.loc)[1,-1].forEach(s=>{const pts=[];for(let k=0;k<=n;k++){const u=k/n,d=opt.loc(u);pts.push(P(u,s*d[0],s*d[1]));}pl(pts,C.or||'#a37a24',s>0?3:1.6,s>0?null:[6,5]);});
  return P;};
const cadran=(x,X,Y,R,list,t)=>{x.lineWidth=1.4;x.strokeStyle=C.grid;x.fillStyle='#fff';x.beginPath();x.arc(X,Y,R+8,0,7);x.fill();x.stroke();x.setLineDash([4,4]);x.beginPath();x.moveTo(X,Y-R-8);x.lineTo(X,Y+R+8);x.stroke();x.setLineDash([]);
  list.forEach(({a,c})=>{x.strokeStyle=c;x.lineWidth=2.6;x.beginPath();for(let k=0;k<=72;k++){const v=inst(a,k*Math.PI/36);k?x.lineTo(X+v[0]*R,Y-v[1]*R):x.moveTo(X+v[0]*R,Y-v[1]*R);}x.stroke();const v=inst(a,t);x.fillStyle=c;x.beginPath();x.arc(X+v[0]*R,Y-v[1]*R,5.5,0,7);x.fill();});};
D.helice=root=>{const u=cadre(root,880,556),{x}=u;let mi='far',tr='a',mo='E',A=270,t=0;const rad=Math.PI/180,or=C.green,bo='#9b2c3f';
  u.p.classList.add('serre','fin');u.choix('Milieu',[['far','Faraday'],['opt','Activité optique'],['bir','Biréfringent']],mi,v=>{mi=v;L.value=A=v==='bir'?90:270;L.oninput();});
  u.choix('Trajet',[['a','Aller'],['r','Aller-retour']],tr,v=>{tr=v;});
  u.choix('Montrer',[['E','Champ total'],['C','Ses deux ondes']],mo,v=>{mo=v;});
  const L=u.curseur('Rotation ou déphasage =',0,540,15,A,v=>v+'°',v=>{A=v;});
  u.boutons(()=>{t=0;});const o=u.lecture(),z1=.14,z2=.86,w=v=>Math.max(0,Math.min(1,(v-z1)/(z2-z1)));
  // ang : angle accumulé ; composantes propres c1, c2 et total
  const sys=ang=>{if(mi==='bir'){const s=Math.SQRT1_2,f=v=>ang(v)*rad;return{c1:v=>[cx(.5,0),cx(.5,0)],c2:v=>{const e=cj(-f(v));return[[-.5*e[0],-.5*e[1]],[.5*e[0],.5*e[1]]];}};}
    const h=(v,s)=>{const f=s*ang(v)*rad,e=cj(f);return[[-s*.5*-e[1]*1,-s*.5*e[0]],[.5*e[0],.5*e[1]]];};return{c1:v=>h(v,1),c2:v=>h(v,-1)};};
  const tot=s=>v=>{const a=s.c1(v),b=s.c2(v);return[[a[0][0]+b[0][0],a[0][1]+b[0][1]],[a[1][0]+b[1][0],a[1][1]+b[1][1]]];};
  return{sim:()=>({t}),image(){t+=.07;},trace(){vide(u);const R=tr==='a'?118:74,Y=tr==='a'?200:112,rows=[{ang:v=>A*w(v),y:Y,s:1}];
    if(tr==='r')rows.push({ang:v=>mi==='opt'?A*w(v):A+A*(1-w(v)),y:330,s:-1});
    x.font='17px '+F;x.textAlign='left';x.textBaseline='alphabetic';
    rows.forEach((q,k)=>{const s=sys(q.ang),T=tot(s),P=rang(x,{x:66,y:q.y,L:720,R,z1,z2,sens:q.s},null,t,{n:mo==='E'?12:5,courbes:mo==='E'?[{a:T,c:C.navy,fl:true}]:[{a:s.c1,c:bo,w:2.4},{a:s.c2,c:or,w:2.4}],loc:mo==='E'&&mi!=='bir'?v=>[Math.sin(q.ang(v)*rad),Math.cos(q.ang(v)*rad)]:null});
      x.fillStyle=C.mut;x.fillText(k?'← retour':'aller →',12,q.y-R-14);
      if(mi==='far'){const a=P(.36,0,1.34),b=P(.52,0,1.34);x.strokeStyle=x.fillStyle='#7d5c17';x.lineWidth=3;x.beginPath();x.moveTo(...a);x.lineTo(...b);x.stroke();x.beginPath();x.moveTo(b[0]+10,b[1]);x.lineTo(b[0]-2,b[1]-6);x.lineTo(b[0]-2,b[1]+6);x.fill();x.fillText('B',b[0]+16,b[1]+6);}});
    if(tr==='r'){x.fillStyle='#0e4a56';x.fillRect(822,40,12,380);x.textAlign='center';x.fillStyle=C.mut;x.fillText('miroir',828,30);x.textAlign='left';}
    const s0=sys(v=>0),e=sys(rows[0].ang),yc=488,cs=[['entrée',tot(s0)(0),C.navy],['sortie',tot(e)(1),bo]];if(tr==='r')cs.push(['après retour',tot(sys(rows[1].ang))(0),or]);
    cs.forEach((q,k)=>{const X=150+k*260;cadran(x,X,yc,44,[{a:q[1],c:q[2]}],t);x.fillStyle=q[2];x.textAlign='left';x.fillText(q[0],X+64,yc+6);});
    const f=mi==='opt'?0:2*A;o.innerHTML=mo==='C'&&mi!=='bir'?'Deux ondes circulaires de sens opposés. L’une avance plus vite : leur somme tourne de <b>'+A+'°</b>.':mi==='bir'?'Déphasage : <b>'+A+'°</b><br>'+(A%180===0?(A%360?'Lame demi-onde : l’axe bascule de 90°':'Polarisation inchangée'):A%180===90?'Lame quart d’onde : circulaire':'Polarisation elliptique'):'Rotation à l’aller : <b>'+A+'°</b>'+(tr==='r'?'<br>Après retour : <b>'+f+'°</b>'+(mi==='opt'?' (elle s’annule)':' (elle double)'):'<br>Courbe bordeaux : la direction du champ décrit une hélice.');}};};
D.kerr=root=>{const u=cadre(root,880,556),{x}=u;let Q=.4,ka=2,t=0,n0=2.5;const bo='#9b2c3f';
  const cs=z=>{const r=Math.hypot(...z);let a=Math.sqrt((r+z[0])/2),b=Math.sqrt(Math.max(0,(r-z[0])/2));return z[1]<0?[a,-b]:[a,b];};
  const LQ=u.curseur('Aimantation du milieu <i>Q</i> =',-.6,.6,.05,Q,v=>fr(v,2),v=>{Q=v;});const LK=u.curseur('Absorption <i>κ</i> =',0,3,.1,ka,v=>fr(v,1),v=>{ka=v;});
  u.boutons(()=>{t=0;});const o=u.lecture();
  const coef=s=>{const n=cs(cm(cm([n0,-ka],[n0,-ka]),[1+s*Q,0]));return cd([1-n[0],-n[1]],[1+n[0],n[1]]);};
  return{sim:()=>({t}),image(){t+=.07;},trace(){vide(u);const rp=coef(1),rm=coef(-1),m=Math.max(Math.hypot(...rp),Math.hypot(...rm));
    // circulaires : a± = (∓j,1)/2 ; signe de la réflexion absorbé dans m
    const s=[(rp[0]+rm[0])/2,(rp[1]+rm[1])/2],d=[(rp[0]-rm[0])/2,(rp[1]-rm[1])/2],ref=[[d[1]/m,-d[0]/m],[s[0]/m,s[1]/m]],inc=[cx(0,0),cx(1,0)];
    x.font='17px '+F;const o1={x:60,y:120,L:610,R:80,z1:0,z2:0,sens:1},o2={x:60,y:330,L:610,R:80,z1:0,z2:0,sens:-1};
    rang(x,o1,null,t,{courbes:[{a:()=>inc,c:C.navy,fl:true}],n:6});rang(x,o2,null,t,{courbes:[{a:()=>ref,c:bo,fl:true}],n:6});
    x.fillStyle='#0e4a56';x.fillRect(716,24,120,408);x.fillStyle='#fff';x.textAlign='center';x.textBaseline='middle';x.fillText('milieu',776,190);x.fillText('aimanté',776,212);
    if(Math.abs(Q)>.01){const g=Q>0?1:-1,l=12+28*Math.abs(Q)/.6,a=776-g*l,b=776+g*l;x.strokeStyle=x.fillStyle='#e0b860';x.lineWidth=4;x.beginPath();x.moveTo(a,250);x.lineTo(b,250);x.stroke();x.beginPath();x.moveTo(b+g*10,250);x.lineTo(b-g*3,242);x.lineTo(b-g*3,258);x.fill();x.fillText('M',776,274);}
    x.textAlign='left';x.textBaseline='alphabetic';x.fillStyle=C.navy;x.fillText('onde incidente →',12,24);x.fillStyle=bo;x.fillText('← onde réfléchie (amplitude normalisée)',12,234);
    cadran(x,150,490,46,[{a:inc,c:C.navy}],t);cadran(x,420,490,46,[{a:ref,c:bo}],t);x.fillStyle=C.navy;x.fillText('incidente',216,496);x.fillStyle=bo;x.fillText('réfléchie',486,496);
    const S0=Math.hypot(...rp)**2+Math.hypot(...rm)**2,th=Math.atan2(...(()=>{const z=cd(rp,rm);return[z[1],z[0]];})())/2*180/Math.PI,el=.5*Math.asin(Math.max(-1,Math.min(1,(Math.hypot(...rp)**2-Math.hypot(...rm)**2)/S0)))*180/Math.PI;
    o.innerHTML='Rotation : <b>'+fr(Math.abs(th)<.005?0:Math.abs(th),2)+'°</b><br>Ellipticité : <b>'+fr(Math.abs(el),2)+'°</b><br>'+(ka<.05?'Sans absorption, la polarisation ne tourne pas.':'Aimantation volontairement exagérée.');}};};
/* ---------- boucle commune ---------- */
window.DEMOS={prepare(sl){const r=sl.querySelector('[data-demo]');if(!r||r._d)return;const d=D[r.dataset.demo](r);r._d=d;if(d.trace)d.trace();},
  courant:null,active(sl){const r=sl.querySelector('[data-demo]');if(r)this.prepare(sl);this.courant=r?r._d:null;}};
let last=0;(function boucle(t){requestAnimationFrame(boucle);const d=DEMOS.courant;if(!d||!d.trace||t-last<30)return;last=t;
  const sl=document.querySelector('.slide.active'),b=sl&&sl.querySelector('.bts .prim'),joue=b&&b.textContent==='Pause';if((joue||d.toujours)&&d.image)d.image();d.trace();})(0);
})();
