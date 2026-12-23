(function(){
const L=[...document.querySelectorAll('.slide')],sc=document.getElementById('scene'),nav=document.getElementById('parties'),num=document.getElementById('num'),nt=document.getElementById('notes');
let i=0,w=null,t0=Date.now();
const parts=[...new Set(L.map(s=>s.dataset.part).filter(Boolean))];
if(parts.length>1)parts.forEach(p=>{const b=document.createElement('button');b.textContent=p;b.onclick=()=>{va(L.findIndex(s=>s.dataset.part===p));b.blur();};nav.appendChild(b);});
function taille(){const k=Math.min(innerWidth/1280,(innerHeight-36)/680);sc.style.transform=`translate(${(innerWidth-1280*k)/2}px,${(innerHeight-36-680*k)/2}px) scale(${k})`;}
const note=()=>{const n=L[i].querySelector('template.notes');return n?n.innerHTML:'<p>Pas de note.</p>';};
function mj(d,e){const M=window.MathJax;if(M&&M.typesetPromise)M.typesetPromise([e]).catch(()=>{});}
function maj(){if(nt){nt.innerHTML=note();if(nt.classList.contains('on'))mj(document,nt);}
  if(w&&!w.closed){const tmp=document.createElement('div');tmp.style.cssText='position:absolute;left:-9999px;width:640px';tmp.innerHTML=note();document.body.appendChild(tmp);
    const fin=()=>{const st=document.getElementById('MJX-SVG-styles');if(st&&!w.document.getElementById('mj')){const z=w.document.createElement('style');z.id='mj';z.textContent=st.textContent;w.document.head.appendChild(z);}w.document.getElementById('c').innerHTML='<h2>'+(i+1)+'. '+(L[i].dataset.titre||'')+'</h2>'+tmp.innerHTML+'<p class="s">Ensuite : '+(L[i+1]?L[i+1].dataset.titre:'fin')+'</p>';tmp.remove();w.scrollTo(0,0);};
    const M=window.MathJax;M&&M.typesetPromise?M.typesetPromise([tmp]).then(fin,fin):fin();}}
const som=document.getElementById('sommaire');
L.forEach(s=>{if(!s.querySelector('.sol'))return;const b=document.createElement('button');b.className='voir';b.textContent=s.classList.contains('exo')?'Voir la solution':'Éléments de réponse';b.onclick=()=>{s.classList.add('vu');b.blur();};b._ref=s.querySelector('.enonce')||s.querySelector('h2');s.appendChild(b);if(s.classList.contains('schema'))b.style.visibility='hidden';});
const place=s=>{const b=s.querySelector('.voir');if(b&&b._ref)b.style.top=(b._ref.offsetTop+b._ref.offsetHeight+26)+'px';};
if(som){let c='';(parts.length?parts:['Diapositives']).forEach(p=>{c+='<section><h3>'+p+'</h3>'+L.map((s,k)=>s.dataset.part===p||!parts.length?'<button data-k="'+k+'">'+(k+1)+'. '+s.dataset.titre+'</button>':'').join('')+'</section>';});som.innerHTML=c;
  som.onclick=e=>{const b=e.target.closest('button');if(b){som.classList.remove('on');va(+b.dataset.k);}};}
const cache=()=>{const s=L[i];return s.querySelector('.sol')&&!s.classList.contains('vu');};
function suit(){if(som)som.classList.remove('on');cache()?L[i].classList.add('vu'):va(i+1);}
function va(n){i=Math.max(0,Math.min(L.length-1,n));L.forEach((s,k)=>s.classList.toggle('active',k===i));num.textContent=(i+1)+' / '+L.length;
  [...nav.children].forEach(b=>b.classList.toggle('on',b.textContent===L[i].dataset.part));
  try{history.replaceState(null,'','#s'+(i+1));}catch(e){location.hash='s'+(i+1);}
  document.body.classList.toggle('nuit',/titre|reflexion/.test(L[i].className));place(L[i]);if(som)som.querySelectorAll('button').forEach(b=>b.classList.toggle('ici',+b.dataset.k===i));
  if(window.DEMOS)DEMOS.active(L[i]);maj();}
function fenetre(){w=window.open('','notesFDTD','width=760,height=820');if(!w)return;
  w.document.body.innerHTML='<div id="h"></div><div id="c"></div>';w.document.title='Notes enseignant';
  w.document.head.innerHTML='<title>Notes enseignant</title><style>body{font:19px/1.5 Segoe UI,Arial;margin:0;padding:64px 28px 28px;color:#1b2733;background:#fff}#h{position:fixed;top:0;left:0;right:0;background:#0e4a56;color:#fff;padding:10px 28px;font-variant-numeric:tabular-nums}h2{color:#0e4a56}code{background:#eef2f7;padding:1px 5px}.s{color:#5b6b7b;border-top:1px solid #ddd;padding-top:10px}</style>';
  w.document.addEventListener('keydown',touche);maj();}
setInterval(()=>{if(w&&!w.closed){const s=Math.floor((Date.now()-t0)/1000),h=w.document.getElementById('h');if(h)h.textContent='Écoulé '+Math.floor(s/3600)+':'+String(Math.floor(s/60)%60).padStart(2,'0')+':'+String(s%60).padStart(2,'0')+'   ·   diapositive '+(i+1)+' / '+L.length;}},500);
function touche(e){if(e.ctrlKey||e.metaKey||e.altKey)return;const k=e.key,curs=e.target&&e.target.type==='range';
  if(!curs&&['ArrowRight','PageDown',' '].includes(k)||k==='PageDown'){e.preventDefault();suit();}
  else if(!curs&&['ArrowLeft','PageUp'].includes(k)||k==='PageUp'){e.preventDefault();va(i-1);}
  else if(k==='Home'&&!curs)va(0);else if(k==='End'&&!curs)va(L.length-1);
  else if(/^p$/i.test(k)){const b=L[i].querySelector('.bts .prim');if(b)b.click();}
  else if(/^f$/i.test(k)){document.fullscreenElement?document.exitFullscreen():document.documentElement.requestFullscreen&&document.documentElement.requestFullscreen();}
  else if(/^g$/i.test(k)&&som)som.classList.toggle('on');
  else if(k==='Escape'&&som)som.classList.remove('on');
  else if(/^s$/i.test(k)&&L[i].querySelector('.sol'))L[i].classList.toggle('vu');
  else if(/^n$/i.test(k)&&nt){nt.classList.toggle('on');maj();}
  else if(/^w$/i.test(k)&&nt)fenetre();}
document.addEventListener('keydown',touche);addEventListener('resize',taille);
document.getElementById('av').onclick=e=>{va(i-1);e.target.blur();};document.getElementById('ap').onclick=e=>{suit();e.target.blur();};
let x0=null;addEventListener('touchstart',e=>{x0=e.target.closest('.demo')?null:e.touches[0].clientX;},{passive:true});
addEventListener('touchend',e=>{if(x0===null)return;const d=e.changedTouches[0].clientX-x0;if(Math.abs(d)>60)va(i+(d<0?1:-1));x0=null;},{passive:true});
taille();const h=location.hash.match(/s(\d+)/);va(h?+h[1]-1:0);window.VA=va;
})();

/* pause de réflexion : compte à rebours, un clic lance ou arrête */
document.querySelectorAll('.minuteur').forEach(b=>{let r=+b.dataset.s,h=null;const f=()=>{b.textContent=Math.floor(r/60)+':'+String(r%60).padStart(2,'0');b.classList.toggle('fini',r===0);};b.setAttribute('aria-label','Compte à rebours');
  b.onclick=e=>{e.stopPropagation();b.blur();if(h){clearInterval(h);h=null;b.classList.remove('va');return;}if(r===0)r=+b.dataset.s;b.classList.add('va');f();h=setInterval(()=>{r--;f();if(r<=0){clearInterval(h);h=null;b.classList.remove('va');}},1000);};});
