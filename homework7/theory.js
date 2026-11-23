const $=s=>document.querySelector(s);
const css=n=>getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const clamp=(v,a,b,d)=>Math.min(b,Math.max(a,Math.round(v)||d));
const fmt=x=>x===Infinity?'∞':!isFinite(x)?'–':x===0?'0':Math.abs(x)>=1e5||Math.abs(x)<1e-3?x.toExponential(2):Math.abs(x)>=100?x.toFixed(0):x.toPrecision(3);
const pc=x=>(100*x).toFixed(x<.001?3:x<.1?2:1)+'%';

function route(){const two=location.hash==='#p2';$('#p1').hidden=two;$('#p2').hidden=!two;$('#l1').className=two?'':'on';$('#l2').className=two?'on':''}
window.onhashchange=route;

/* ---------- helpers: random numbers, normal cdf, plotting ---------- */
let spare=null;
function randn(){if(spare!==null){const s=spare;spare=null;return s}let u=0;while(!u)u=Math.random();const r=Math.sqrt(-2*Math.log(u)),a=2*Math.PI*Math.random();spare=r*Math.sin(a);return r*Math.cos(a)}
function erf(x){const t=1/(1+.3275911*Math.abs(x)),y=1-(((((1.061405429*t-1.453152027)*t)+1.421413741)*t-.284496736)*t+.254829592)*t*Math.exp(-x*x);return x>=0?y:-y}
const Phi=x=>.5*(1+erf(x/Math.SQRT2));
function ksNormal(z){const s=[...z].sort((a,b)=>a-b),m=s.length;let d=0;s.forEach((x,i)=>{const F=Phi(x);d=Math.max(d,Math.abs((i+1)/m-F),Math.abs(i/m-F))});return d}
function frame(cv,x0,x1,y0,y1,xt,yt){
 const c=cv.getContext('2d'),W=cv.width,H=cv.height,L=46,R=8,T=8,B=24;
 c.clearRect(0,0,W,H);c.font='10px monospace';c.lineWidth=1;c.setLineDash([]);c.globalAlpha=1;
 const X=x=>L+(x-x0)/(x1-x0)*(W-L-R),Y=y=>H-B-(y-y0)/(y1-y0)*(H-B-T);
 c.strokeStyle=css('--line');c.fillStyle=css('--mute');
 yt.forEach(([v,l])=>{c.beginPath();c.moveTo(L,Y(v));c.lineTo(W-R,Y(v));c.stroke();c.fillText(l,2,Y(v)+3)});
 xt.forEach(([v,l])=>c.fillText(l,X(v)-8,H-8));
 c.strokeRect(L,T,W-L-R,H-T-B);c.save();c.beginPath();c.rect(L,T,W-L-R,H-T-B);c.clip();
 return{c,X,Y,W,H,done:()=>c.restore()};
}
const lin=(a,b,k=4)=>[...Array(k+1)].map((_,i)=>{const v=a+(b-a)*i/k;return[v,fmt(v)]});
function legend(f,names,cols){f.c.font='11px monospace';names.forEach((n,k)=>{f.c.fillStyle=cols[k];f.c.fillText('● '+n,f.W-170,22+14*k)})}
function hist(cv,data,mu,sd){
 let lo=Infinity,hi=-Infinity;for(const x of data){if(x<lo)lo=x;if(x>hi)hi=x}
 const bins=30,w=(hi-lo)/bins||1,cnt=Array(bins).fill(0);for(const x of data)cnt[Math.min(bins-1,Math.floor((x-lo)/w))]++;
 const dens=cnt.map(c=>c/(data.length*w)),pdf=x=>Math.exp(-.5*((x-mu)/sd)**2)/(sd*Math.sqrt(2*Math.PI));
 const x0=Math.min(lo,mu-3.5*sd),x1=Math.max(hi,mu+3.5*sd),ym=Math.max(...dens,pdf(mu))*1.1;
 const f=frame(cv,x0,x1,0,ym,lin(x0,x1),lin(0,ym,3)),c=f.c;
 c.fillStyle=css('--acc2');c.globalAlpha=.6;dens.forEach((d,i)=>c.fillRect(f.X(lo+i*w),f.Y(d),f.X(lo+(i+1)*w)-f.X(lo+i*w)-1,f.Y(0)-f.Y(d)));
 c.globalAlpha=1;c.strokeStyle=css('--acc');c.lineWidth=2;c.beginPath();
 for(let i=0;i<=200;i++){const x=x0+(x1-x0)*i/200;i?c.lineTo(f.X(x),f.Y(pdf(x))):c.moveTo(f.X(x),f.Y(pdf(x)))}c.stroke();f.done();
}
function logLog(cv,xs,series,names,dashed){
 const lx=xs.map(Math.log10),all=series.flat().filter(v=>v>0&&isFinite(v)).map(Math.log10);
 let lo=Math.floor(Math.min(...all)),hi=Math.ceil(Math.max(...all));if(hi===lo)hi=lo+1;
 const f=frame(cv,lx[0],lx[lx.length-1],lo,hi,xs.map((x,i)=>[lx[i],String(x)]),[...Array(hi-lo+1)].map((_,i)=>[lo+i,'1e'+(lo+i)])),cols=[css('--acc2'),css('--acc'),css('--ink')];
 series.forEach((s,k)=>{f.c.strokeStyle=cols[k];f.c.fillStyle=cols[k];f.c.lineWidth=2;f.c.setLineDash(dashed&&dashed[k]?[5,4]:[]);f.c.beginPath();
  s.forEach((v,i)=>{const X=f.X(lx[i]),Y=f.Y(Math.log10(Math.max(v,1e-300)));i?f.c.lineTo(X,Y):f.c.moveTo(X,Y)});f.c.stroke();f.c.setLineDash([])});
 f.done();legend(f,names,cols);
}

/* =================================================================
   PART 1 – modes of convergence
   ================================================================= */
const DISTS={
 bern:{mu:.3,v:.21,draw:()=>Math.random()<.3?1:0},
 unif:{mu:.5,v:1/12,draw:Math.random},
 exp:{mu:1,v:1,draw:()=>-Math.log(1-Math.random())},
 cauchy:{mu:0,v:Infinity,bad:true,draw:()=>Math.tan(Math.PI*(Math.random()-.5))}};
function labA(){
 const D=DISTS[$('#dA').value],eps=+$('#epsA').value>0?+$('#epsA').value:.05,nmax=clamp(+$('#nA').value,100,5000,1000),m=clamp(+$('#mA').value,50,2000,500);
 const cps=[10,30,100,300,1000,3000].filter(c=>c<nmax).concat(nmax),sd=Math.sqrt(D.v);
 const ks=[];for(let i=1;i<=nmax;i=Math.max(i+1,Math.floor(i*1.03)))ks.push(i);
 const marks=[...new Set([...ks,...cps])].sort((a,b)=>a-b),cpi=new Map(cps.map((c,i)=>[c,i]));
 const st=cps.map(()=>({ex:0,sq:0,z:[]})),last=new Int32Array(m),paths=[];
 for(let j=0;j<m;j++){
  let s=0,l=0,q=0;const path=j<8?[]:null;
  for(let i=1;i<=nmax;i++){
   s+=D.draw();const mean=s/i,dev=mean-D.mu;if(Math.abs(dev)>eps)l=i;
   if(i===marks[q]){if(cpi.has(i)){const o=st[cpi.get(i)];o.ex+=Math.abs(dev)>eps?1:0;o.sq+=dev*dev;o.z.push(Math.sqrt(i)*dev/sd)}if(path)path.push(mean);q++}}
  last[j]=l;if(path)paths.push(path);
 }
 $('#tabA').innerHTML=cps.map((n,i)=>{const o=st[i],sa=last.filter(v=>v>=n).length/m;
  return`<tr><td>${n}</td><td>${pc(o.ex/m)}</td><td>${pc(sa)}</td><td>${D.bad?'∞ (does not exist)':fmt(o.sq/m)+' / '+fmt(D.v/n)}</td><td>${D.bad?'–':ksNormal(o.z).toFixed(3)}</td></tr>`}).join('');
 // trajectories of the running mean
 const half=D.bad?3:Math.max(5*eps,1.2*Math.sqrt(D.v/10)),lx=marks.map(Math.log10);
 const f=frame($('#pathA'),0,Math.log10(nmax),D.mu-half,D.mu+half,[...Array(Math.floor(Math.log10(nmax))+1)].map((_,i)=>[i,'1e'+i]),lin(D.mu-half,D.mu+half));
 f.c.globalAlpha=.75;f.c.strokeStyle=css('--acc2');f.c.lineWidth=1;
 paths.forEach(p=>{f.c.beginPath();p.forEach((y,i)=>i?f.c.lineTo(f.X(lx[i]),f.Y(y)):f.c.moveTo(f.X(lx[i]),f.Y(y)));f.c.stroke()});
 f.c.globalAlpha=1;f.c.strokeStyle=css('--acc');f.c.lineWidth=2;f.c.setLineDash([5,4]);
 [D.mu-eps,D.mu+eps].forEach(y=>{f.c.beginPath();f.c.moveTo(f.X(0),f.Y(y));f.c.lineTo(f.X(Math.log10(nmax)),f.Y(y));f.c.stroke()});f.done();
 if(D.bad){const g=$('#histA').getContext('2d');g.clearRect(0,0,999,999);g.fillStyle=css('--ink');g.font='12px monospace';g.fillText('no CLT for the Cauchy law:',60,120);g.fillText('the mean of n values is again Cauchy',60,138)}
 else hist($('#histA'),st[st.length-1].z,0,1);
 $('#nTxtA').textContent=nmax;
}
['dA','epsA','nA','mA'].forEach(id=>$('#'+id).onchange=labA);$('#goA').onclick=labA;

/* ---------- counterexamples ---------- */
const blockOf=n=>{let j=1;while(j*(j+1)/2<n)j++;return[j,n-j*(j-1)/2]};     // n-th interval of the "typewriter" sequence
const XN={
 ex1:(n,w)=>{const[j,i]=blockOf(n);return w>=(i-1)/j&&w<i/j?1:0},
 ex2:(n,w)=>w<1/n?n:0,
 ex3:(n,z)=>(n%2?-1:1)*z};
function seqView(){
 const w=$('#omega').dataset.w=String(Math.random()),ex=$('#ex').value;let h='',ones=[];
 if(ex==='ex3'){$('#seq').innerHTML='';$('#seqTxt').textContent='';return}
 for(let n=1;n<=120;n++){const v=XN[ex](n,+w);h+=`<i class="${v?'one':''}" title="n=${n}: ${v}"></i>`;if(v)ones.push(n)}
 $('#seq').innerHTML=h;
 $('#seqTxt').innerHTML=ex==='ex1'?`ω = ${(+w).toFixed(3)}. The sequence is 1 exactly once in every block (positions ${ones.slice(0,8).join(', ')}, …), so it never settles at 0.`
  :`ω = ${(+w).toFixed(3)}. X<sub>n</sub> is nonzero only for n = ${ones.length?ones.join(', '):'(none in the first 120 terms)'} and is 0 from n = ${Math.floor(1/(+w))+1} on, so it converges to 0 for this ω.`;
}
function labB(){
 const ex=$('#ex').value,M=4000,ns=[1,2,5,10,20,50,100,200,500],eps=.1;
 const head={ex1:['P(X<sub>n</sub> = 1)','E[X<sub>n</sub>²]'],ex2:['P(X<sub>n</sub> ≠ 0)','E[X<sub>n</sub>²]'],ex3:['P(|X<sub>n</sub> − Z| &gt; 0.1)','E|X<sub>n</sub> − Z|²']}[ex];
 $('#hB').innerHTML=`<th>n</th><th>${head[0]}</th><th>${head[1]}</th>`+(ex==='ex3'?'<th>KS distance of X<sub>n</sub> to N(0,1)</th>':'');
 $('#tabB').innerHTML=ns.map(n=>{
  let p=0,sq=0;const zs=[];
  for(let i=0;i<M;i++){const w=ex==='ex3'?randn():Math.random(),x=XN[ex](n,w);
   if(ex==='ex3'){const d=x-w;if(Math.abs(d)>eps)p++;sq+=d*d;zs.push(x)}else{if(x!==0)p++;sq+=x*x}}
  return`<tr><td>${n}</td><td>${pc(p/M)}</td><td>${fmt(sq/M)}</td>${ex==='ex3'?`<td>${ksNormal(zs).toFixed(3)}</td>`:''}</tr>`}).join('');
 seqView();
}
$('#ex').onchange=labB;$('#omega').onclick=seqView;

/* ---------- why sqrt(n): variance scaling, with optional correlation ---------- */
function labC(){
 const a=+$('#alpha').value,rho=+$('#rho').value;$('#av').textContent=a.toFixed(2);$('#rv').textContent=rho.toFixed(2);
 const m=2000,cps=[10,30,100,300,1000],nmax=1000,sums=cps.map(()=>new Float64Array(m)),sr=Math.sqrt(rho),si=Math.sqrt(1-rho);
 for(let j=0;j<m;j++){const z0=randn();let s=0,q=0;
  for(let i=1;i<=nmax;i++){s+=sr*z0+si*randn();if(i===cps[q]){sums[q][j]=s;q++}}}
 const v=arr=>{const mu=arr.reduce((x,y)=>x+y)/m;return arr.reduce((x,y)=>x+(y-mu)**2,0)/m};
 const simV=[],thV=[];
 $('#tabC').innerHTML=cps.map((n,i)=>{
  const vs=v(sums[i]),th=n*(1+(n-1)*rho);                       // Var(S_n) = n (1 + (n-1) rho) for unit variances
  const vm=vs/n**2,tm=th/n**2,vn=vs/n**(2-2*a),tn=th/n**(2-2*a);   // Var(S_n/n) and Var(n^a * mean)
  simV.push(vn);thV.push(tn);
  return`<tr><td>${n}</td><td>${fmt(vs)} / ${fmt(th)}</td><td>${fmt(vm)} / ${fmt(tm)}</td><td>${fmt(vn)} / ${fmt(tn)}</td></tr>`}).join('');
 logLog($('#plotC'),cps,[simV,thV],['simulated','theory'],[false,true]);
}
['alpha','rho'].forEach(id=>$('#'+id).onchange=labC);$('#alpha').oninput=()=>$('#av').textContent=(+$('#alpha').value).toFixed(2);$('#rho').oninput=()=>$('#rv').textContent=(+$('#rho').value).toFixed(2);

/* =================================================================
   PART 2 – conditional probability and Bayes
   ================================================================= */
function medical(){
 const pr=Math.min(1,Math.max(0,+$('#prev').value/100)),se=Math.min(1,Math.max(0,+$('#sens').value/100)),sp=Math.min(1,Math.max(0,+$('#spec').value/100)),N=100000;
 const tp=N*pr*se,fn=N*pr*(1-se),fpos=N*(1-pr)*(1-sp),tn=N*(1-pr)*sp,pos=tp+fpos;
 const ppv=pos?tp/pos:NaN,npv=(tn+fn)?tn/(tn+fn):NaN,p2=(tp*se)/(tp*se+fpos*(1-sp));
 const seg=(v,c,l)=>`<span style="flex:${Math.max(v,N*.002)};background:${c}">${v>N*.03?l:''}</span>`;
 $('#bars').innerHTML=`<div class="bar">${seg(tp,'var(--acc)','TP '+Math.round(tp))}${seg(fpos,'#8a6d3b','FP '+Math.round(fpos))}</div>
  <div class="mute">All ${Math.round(pos)} positive results out of ${N.toLocaleString()} people: how many are really ill?</div>`;
 $('#medOut').innerHTML=`<table><tr><th></th><th>test +</th><th>test −</th><th>total</th></tr>
  <tr><th class="rh">ill</th><td>${Math.round(tp)}</td><td>${Math.round(fn)}</td><td>${Math.round(N*pr)}</td></tr>
  <tr><th class="rh">healthy</th><td>${Math.round(fpos)}</td><td>${Math.round(tn)}</td><td>${Math.round(N*(1-pr))}</td></tr></table>
  <p>P(ill | +) = P(+ | ill)·P(ill) / P(+) = <b>${pc(ppv)}</b>. P(healthy | −) = <b>${pc(npv)}</b>. After a <em>second</em> independent positive test the posterior becomes <b>${pc(p2)}</b> (yesterday's posterior is today's prior).</p>`;
}
['prev','sens','spec'].forEach(id=>$('#'+id).oninput=medical);

/* Beta-Binomial: lgamma and the Beta density */
function lgam(x){const c=[76.18009172947146,-86.50532032941677,24.01409824083091,-1.231739572450155,.1208650973866179e-2,-.5395239384953e-5];
 let y=x,t=x+5.5;t-=(x+.5)*Math.log(t);let s=1.000000000190015;for(const v of c)s+=v/++y;return-t+Math.log(2.5066282746310005*s/x)}
const betaPdf=(x,a,b)=>x<=0||x>=1?0:Math.exp(lgam(a+b)-lgam(a)-lgam(b)+(a-1)*Math.log(x)+(b-1)*Math.log(1-x));
function betaSummary(a,b){
 const G=2000,cdf=[];let s=0;for(let i=0;i<G;i++){s+=betaPdf((i+.5)/G,a,b)/G;cdf.push(s)}
 const q=p=>{const t=p*s;let i=0;while(i<G-1&&cdf[i]<t)i++;return(i+.5)/G};
 return{mean:a/(a+b),mode:a>1&&b>1?(a-1)/(a+b-2):a<=1&&b>1?0:b<=1&&a>1?1:NaN,lo:q(.025),hi:q(.975),gt:1-cdf[Math.floor(G/2)-1]/s};
}
const PRIORS={flat:[1,1,'flat Beta(1,1)'],jef:[.5,.5,'Jeffreys Beta(½,½)'],skep:[20,20,'"it is a fair coin" Beta(20,20)'],opt:[8,2,'"mostly heads" Beta(8,2)']};
function coin(){
 const[a,b]=PRIORS[$('#prior').value],h=clamp(+$('#heads').value,0,1e6,0),t=clamp(+$('#tails').value,0,1e6,0),n=h+t;
 const pa=a+h,pb=b+t,post=betaSummary(pa,pb),w=n/(a+b+n);
 const G=400,xs=[...Array(G)].map((_,i)=>(i+.5)/G),pri=xs.map(x=>betaPdf(x,a,b)),lik=xs.map(x=>betaPdf(x,h+1,t+1)),pst=xs.map(x=>betaPdf(x,pa,pb));
 const ymax=Math.max(...pst,...lik,...pri.slice(8,G-8))*1.15,f=frame($('#coinPlot'),0,1,0,ymax,lin(0,1),lin(0,ymax,3)),c=f.c,cols=[css('--mute'),css('--acc2'),css('--acc')];
 [[pri,0,[5,4]],[lik,1,[2,3]],[pst,2,[]]].forEach(([ys,k,dash])=>{c.strokeStyle=cols[k];c.lineWidth=2.2;c.setLineDash(dash);c.beginPath();ys.forEach((y,i)=>i?c.lineTo(f.X(xs[i]),f.Y(Math.min(y,ymax*2))):c.moveTo(f.X(xs[i]),f.Y(Math.min(y,ymax*2))));c.stroke()});
 f.done();legend(f,['prior','likelihood (scaled)','posterior'],cols);
 $('#coinOut').innerHTML=`<p>Data: ${h} head${h===1?'':'s'}, ${t} tail${t===1?'':'s'} (n = ${n}). Posterior = Beta(${pa}, ${pb}).<br>
 Prior mean ${(a/(a+b)).toFixed(3)} · data proportion (MLE) ${n?(h/n).toFixed(3):'–'} · <b>posterior mean ${post.mean.toFixed(3)}</b> = ${(100*w).toFixed(0)}% data + ${(100-100*w).toFixed(0)}% prior.<br>
 Posterior mode ${isFinite(post.mode)?post.mode.toFixed(3):'–'} · 95% credible interval [${post.lo.toFixed(3)}, ${post.hi.toFixed(3)}] · P(θ &gt; 0.5 | data) = ${pc(post.gt)}</p>`;
 $('#priorTab').innerHTML=Object.values(PRIORS).map(([a2,b2,name])=>{const s=betaSummary(a2+h,b2+t);return`<tr><td>${name}</td><td>${(a2/(a2+b2)).toFixed(3)}</td><td>${s.mean.toFixed(3)}</td><td>[${s.lo.toFixed(3)}, ${s.hi.toFixed(3)}]</td><td>${pc(s.gt)}</td></tr>`}).join('');
}
function flips(k){const th=+$('#theta').value;let h=0;for(let i=0;i<k;i++)if(Math.random()<th)h++;$('#heads').value=(+$('#heads').value||0)+h;$('#tails').value=(+$('#tails').value||0)+k-h;coin()}
$('#f1').onclick=()=>flips(1);$('#f10').onclick=()=>flips(10);$('#f100').onclick=()=>flips(100);$('#f1000').onclick=()=>flips(1000);
$('#reset').onclick=()=>{$('#heads').value=0;$('#tails').value=0;coin()};
$('#theta').oninput=()=>$('#tv').textContent=(+$('#theta').value).toFixed(2);
['prior','heads','tails'].forEach(id=>$('#'+id).onchange=coin);

/* ---------- init ---------- */
$('#heads').value=3;$('#tails').value=1;
route();labA();labB();labC();medical();coin();
