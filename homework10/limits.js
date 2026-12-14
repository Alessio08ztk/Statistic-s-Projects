const $=s=>document.querySelector(s);
const css=n=>getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const clamp=(v,a,b,d)=>Math.min(b,Math.max(a,Math.round(v)||d));
const num=(id,d)=>{const v=parseFloat($('#'+id).value);return isFinite(v)?v:d};
const fmt=x=>x===Infinity?'∞':!isFinite(x)?'–':x===0?'0':Math.abs(x)>=1e5||Math.abs(x)<1e-3?x.toExponential(2):+x.toPrecision(4)+'';
const lin=(a,b,k=4)=>[...Array(k+1)].map((_,i)=>{const v=a+(b-a)*i/k;return[v,fmt(+v.toPrecision(3))]});
let spare=null;
function randn(){if(spare!==null){const s=spare;spare=null;return s}let u=0;while(!u)u=Math.random();const r=Math.sqrt(-2*Math.log(u)),a=2*Math.PI*Math.random();spare=r*Math.sin(a);return r*Math.cos(a)}
const LF=[0];for(let i=1;i<=7000;i++)LF[i]=LF[i-1]+Math.log(i);   // log factorials

function route(){const h=location.hash,k=h==='#p2'?2:h==='#p3'?3:1;
 ['p1','p2','p3'].forEach((id,i)=>$('#'+id).hidden=i+1!==k);['l1','l2','l3'].forEach((id,i)=>$('#'+id).className=i+1===k?'on':'')}
window.onhashchange=route;

function frame(cv,x0,x1,y0,y1,xt,yt){
 const c=cv.getContext('2d'),W=cv.width,H=cv.height,L=46,R=8,T=8,B=24;
 c.clearRect(0,0,W,H);c.font='10px monospace';c.lineWidth=1;c.setLineDash([]);c.globalAlpha=1;
 const X=x=>L+(x-x0)/(x1-x0)*(W-L-R),Y=y=>H-B-(y-y0)/(y1-y0)*(H-B-T);
 c.strokeStyle=css('--line');c.fillStyle=css('--mute');
 yt.forEach(([v,l])=>{c.beginPath();c.moveTo(L,Y(v));c.lineTo(W-R,Y(v));c.stroke();c.fillText(l,2,Y(v)+3)});
 xt.forEach(([v,l])=>c.fillText(l,X(v)-8,H-8));
 c.strokeRect(L,T,W-L-R,H-T-B);c.save();c.beginPath();c.rect(L,T,W-L-R,H-T-B);c.clip();
 return{c,X,Y,W,H,L,R,T,B,done:()=>c.restore()};
}
function legend(f,names,cols){f.c.font='11px monospace';names.forEach((n,k)=>{f.c.fillStyle=cols[k];f.c.fillText('— '+n,f.W-190,22+14*k)})}
function histPlot(cv,data,pdf){
 let lo=Infinity,hi=-Infinity;for(const v of data){if(v<lo)lo=v;if(v>hi)hi=v}
 const bins=40,w=(hi-lo)/bins||1,cnt=Array(bins).fill(0);data.forEach(v=>cnt[Math.min(bins-1,Math.floor((v-lo)/w))]++);
 const dens=cnt.map(c=>c/(data.length*w));let ym=Math.max(...dens);for(let i=0;i<=100;i++)ym=Math.max(ym,pdf(lo+(hi-lo)*i/100));ym*=1.1;
 const f=frame(cv,lo,hi,0,ym,lin(lo,hi),lin(0,ym,3)),c=f.c;
 c.fillStyle=css('--acc2');c.globalAlpha=.6;dens.forEach((d,i)=>c.fillRect(f.X(lo+i*w),f.Y(d),f.X(lo+(i+1)*w)-f.X(lo+i*w)-1,f.Y(0)-f.Y(d)));
 c.globalAlpha=1;c.strokeStyle=css('--acc');c.lineWidth=2;c.beginPath();
 for(let i=0;i<=200;i++){const x=lo+(hi-lo)*i/200;i?c.lineTo(f.X(x),f.Y(pdf(x))):c.moveTo(f.X(x),f.Y(pdf(x)))}c.stroke();f.done();
}

/* =================================================================
   PART 1 – GBM and Ornstein–Uhlenbeck
   ================================================================= */
function params(){return{T:Math.max(.1,num('T',5)),steps:clamp(num('steps',500),20,2000,500),M:clamp(num('M',2000),100,5000,2000),scheme:$('#scheme').value,
 s0:Math.max(1e-6,num('s0',1)),mu:num('mu',.05),sg:Math.max(1e-6,num('sg',.3)),x0:num('x0',1),mm:num('mm',1),th:Math.max(1e-3,num('th',2)),so:Math.max(1e-6,num('so',.3))}}
function simulate(P){
 const N=P.steps,dt=P.T/N,sq=Math.sqrt(dt),K=Math.min(P.M,15),cps=[Math.round(N/4),Math.round(N/2),N];
 const eAt=Math.exp(-P.th*dt),sdOU=P.so*Math.sqrt((1-Math.exp(-2*P.th*dt))/(2*P.th)),drift=(P.mu-P.sg*P.sg/2)*dt,vol=P.sg*sq;
 const G=cps.map(()=>new Float64Array(P.M)),O=cps.map(()=>new Float64Array(P.M)),gp=[],op=[];
 for(let j=0;j<P.M;j++){
  let s=P.s0,x=P.x0,ci=0;const ga=j<K?new Float64Array(N+1):null,oa=j<K?new Float64Array(N+1):null;if(ga){ga[0]=s;oa[0]=x}
  for(let i=1;i<=N;i++){
   const z=randn();                                   // the same noise drives both processes on the first K paths
   if(P.scheme==='exact'){s*=Math.exp(drift+vol*z);x=P.mm+(x-P.mm)*eAt+sdOU*z}
   else{s+=P.mu*s*dt+P.sg*s*sq*z;x+=P.th*(P.mm-x)*dt+P.so*sq*z}
   if(ga){ga[i]=s;oa[i]=x}
   if(i===cps[ci]){G[ci][j]=s;O[ci][j]=x;ci++}
  }
  if(ga){gp.push(ga);op.push(oa)}
 }
 return{G,O,gp,op,cps,dt};
}
const palette=()=>[css('--acc'),css('--acc2'),css('--ink'),css('--mute')];
function pathPlot(cv,T,series,band){
 let lo=Infinity,hi=-Infinity;series.forEach(s=>{for(const v of s.y){if(v<lo)lo=v;if(v>hi)hi=v}});const pad=(hi-lo)*.05||1;lo-=pad;hi+=pad;
 const f=frame(cv,0,T,lo,hi,lin(0,T),lin(lo,hi)),c=f.c,N=series[0].y.length-1;
 series.forEach(s=>{c.strokeStyle=s.col;c.globalAlpha=s.alpha||.8;c.lineWidth=s.w||1;c.setLineDash(s.dash||[]);c.beginPath();s.y.forEach((v,i)=>i?c.lineTo(f.X(T*i/N),f.Y(v)):c.moveTo(f.X(T*i/N),f.Y(v)));c.stroke()});
 c.globalAlpha=1;
 if(band){[[band.mean,[]],[t=>band.mean(t)+2*band.sd(t),[5,4]],[t=>band.mean(t)-2*band.sd(t),[5,4]]].forEach(([fn,d])=>{c.strokeStyle=css('--acc');c.lineWidth=2;c.setLineDash(d);c.beginPath();
  for(let i=0;i<=100;i++){const t=T*i/100;i?c.lineTo(f.X(t),f.Y(fn(t))):c.moveTo(f.X(t),f.Y(fn(t)))}c.stroke()});c.setLineDash([])}
 f.done();
}
function run1(){
 const P=params(),R=simulate(P),pal=palette();
 const gM=t=>P.s0*Math.exp(P.mu*t),gV=t=>P.s0**2*Math.exp(2*P.mu*t)*(Math.exp(P.sg**2*t)-1);
 const oM=t=>P.mm+(P.x0-P.mm)*Math.exp(-P.th*t),oV=t=>P.so**2/(2*P.th)*(1-Math.exp(-2*P.th*t));
 pathPlot($('#cG'),P.T,R.gp.map(y=>({y,col:pal[1]})),{mean:gM,sd:t=>Math.sqrt(gV(t))});
 pathPlot($('#cO'),P.T,R.op.map(y=>({y,col:pal[1]})),{mean:oM,sd:t=>Math.sqrt(oV(t))});
 const ov=[];for(let k=0;k<4;k++){ov.push({y:R.gp[k],col:pal[k],w:1.6,alpha:.9});ov.push({y:R.op[k],col:pal[k],w:1.6,alpha:.9,dash:[5,3]})}
 pathPlot($('#cB'),P.T,ov,null);
 const gpdf=s=>{const m=(P.mu-P.sg**2/2)*P.T,v=P.sg**2*P.T;return s<=0?0:Math.exp(-((Math.log(s/P.s0)-m)**2)/(2*v))/(s*Math.sqrt(2*Math.PI*v))};
 const opdf=x=>{const m=oM(P.T),v=oV(P.T);return Math.exp(-((x-m)**2)/(2*v))/Math.sqrt(2*Math.PI*v)};
 histPlot($('#hG'),Array.from(R.G[2]),gpdf);histPlot($('#hO'),Array.from(R.O[2]),opdf);
 const mean=a=>a.reduce((s,v)=>s+v,0)/a.length,vr=a=>{const m=mean(a);return a.reduce((s,v)=>s+(v-m)**2,0)/(a.length-1)};
 let h='';R.cps.forEach((c,i)=>{const t=c*R.dt;
  h+=`<tr><td>GBM</td><td>${fmt(t)}</td><td>${fmt(mean(R.G[i]))} / ${fmt(gM(t))}</td><td>${fmt(vr(R.G[i]))} / ${fmt(gV(t))}</td></tr>`});
 R.cps.forEach((c,i)=>{const t=c*R.dt;
  h+=`<tr><td>OU</td><td>${fmt(t)}</td><td>${fmt(mean(R.O[i]))} / ${fmt(oM(t))}</td><td>${fmt(vr(R.O[i]))} / ${fmt(oV(t))}</td></tr>`});
 $('#tab1').innerHTML=h;
 const neg=Array.from(R.O[2]).filter(v=>v<0).length/P.M,below=Array.from(R.G[2]).filter(v=>v<P.s0).length/P.M;
 $('#note1').innerHTML=`At t = T: share of OU paths below 0 = <b>${(100*neg).toFixed(1)}%</b> (GBM paths are always positive); share of GBM paths below S<sub>0</sub> = <b>${(100*below).toFixed(1)}%</b>. Stationary law of the OU process: N(${fmt(P.mm)}, ${fmt(P.so**2/(2*P.th))}), standard deviation ${fmt(P.so/Math.sqrt(2*P.th))}.`;
}
['T','steps','M','scheme','s0','mu','sg','x0','mm','th','so'].forEach(id=>$('#'+id).onchange=run1);$('#go1').onclick=run1;

/* =================================================================
   PART 2 – Multinomial -> Poisson
   ================================================================= */
const logMulti=(n,ks,lams)=>{const s=ks.reduce((a,b)=>a+b,0),L=lams.reduce((a,b)=>a+b,0);if(s>n)return-Infinity;
 let lp=LF[n]-LF[n-s]+(n-s)*Math.log1p(-L/n);ks.forEach((k,i)=>{lp+=-LF[k]+k*Math.log(lams[i]/n)});return lp};
const logPois=(ks,lams)=>ks.reduce((lp,k,i)=>lp-lams[i]+k*Math.log(lams[i])-LF[k],0);
function lamsIn(){return[num('lam1',2),num('lam2',1),num('lam3',.5)].map(v=>Math.max(.01,v))}
function tv(n,lams,R=14){let s=0,fm=0,fp=0;
 for(let a=0;a<=R;a++)for(let b=0;b<=R;b++)for(let c=0;c<=R;c++){const m=Math.exp(logMulti(n,[a,b,c],lams)),p=Math.exp(logPois([a,b,c],lams));s+=Math.abs(m-p);fm+=m;fp+=p}
 return .5*(s+(1-fm)+(1-fp))}
const NS2=[5,10,20,50,100,200,500,1000,2000,5000];
function run2(){
 const lams=lamsIn(),L=lams.reduce((a,b)=>a+b,0),pt=[num('pt1',2),num('pt2',1),num('pt3',0)].map(v=>Math.max(0,Math.round(v)));
 const ns=NS2.filter(n=>n>L+1),tvs=ns.map(n=>tv(n,lams)),pp=Math.exp(logPois(pt,lams));
 $('#tab2').innerHTML=ns.map((n,i)=>{const mp=Math.exp(logMulti(n,pt,lams));
  return`<tr><td>${n}</td><td>${fmt(mp)}</td><td>${fmt(pp)}</td><td>${fmt(mp/pp-1)}</td><td>${tvs[i].toExponential(2)}</td><td>${fmt(-lams[0]*lams[1]/n)}</td></tr>`}).join('');
 $('#ptTxt').textContent=`(${pt.join(', ')})`;
 // total variation distance against n, log-log, with a 1/n reference line
 const lx=ns.map(Math.log10),ly=tvs.map(Math.log10),lo=Math.floor(Math.min(...ly)-.3),hi=Math.ceil(Math.max(...ly)+.1);
 const f=frame($('#tvPlot'),lx[0],lx[lx.length-1],lo,hi,ns.map((n,i)=>[lx[i],String(n)]).filter((_,i)=>i%2===0),[...Array(hi-lo+1)].map((_,i)=>[lo+i,'1e'+(lo+i)])),c=f.c;
 c.strokeStyle=css('--mute');c.lineWidth=1.5;c.setLineDash([5,4]);c.beginPath();c.moveTo(f.X(lx[0]),f.Y(ly[0]));c.lineTo(f.X(lx[lx.length-1]),f.Y(ly[0]-(lx[lx.length-1]-lx[0])));c.stroke();c.setLineDash([]);
 c.strokeStyle=css('--acc');c.fillStyle=css('--acc');c.lineWidth=2;c.beginPath();ly.forEach((v,i)=>i?c.lineTo(f.X(lx[i]),f.Y(v)):c.moveTo(f.X(lx[i]),f.Y(v)));c.stroke();
 ly.forEach((v,i)=>{c.beginPath();c.arc(f.X(lx[i]),f.Y(v),3,0,7);c.fill()});f.done();legend(f,['distance','slope −1 (∝ 1/n)'],[css('--acc'),css('--mute')]);
 bars();
}
function bars(){
 const lams=lamsIn(),L=lams.reduce((a,b)=>a+b,0),n=Math.max(Math.ceil(L)+2,clamp(num('nsel',20),Math.ceil(L)+2,5000,20)),l=lams[0],p=l/n,jm=Math.ceil(l+5*Math.sqrt(l))+2;
 const bin=j=>j>n?0:Math.exp(LF[n]-LF[j]-LF[n-j]+j*Math.log(p)+(n-j)*Math.log1p(-p)),poi=j=>Math.exp(-l+j*Math.log(l)-LF[j]);
 const ym=Math.max(...[...Array(jm+1)].map((_,j)=>Math.max(bin(j),poi(j))))*1.15,f=frame($('#mnBars'),-.5,jm+.5,0,ym,lin(0,jm),lin(0,ym,3)),c=f.c;
 c.fillStyle=css('--acc2');c.globalAlpha=.6;for(let j=0;j<=jm;j++)c.fillRect(f.X(j-.4),f.Y(bin(j)),f.X(j+.4)-f.X(j-.4),f.Y(0)-f.Y(bin(j)));
 c.globalAlpha=1;c.fillStyle=css('--acc');for(let j=0;j<=jm;j++){c.beginPath();c.arc(f.X(j),f.Y(poi(j)),3.5,0,7);c.fill()}f.done();
 $('#nTxt').textContent=n;
}
['lam1','lam2','lam3','pt1','pt2','pt3'].forEach(id=>$('#'+id).onchange=run2);$('#nsel').onchange=bars;
$('#mc').onclick=()=>{
 const lams=lamsIn(),L=lams.reduce((a,b)=>a+b,0),n=Math.max(Math.ceil(L)+2,clamp(num('nsel',20),Math.ceil(L)+2,5000,20)),R=2000,cum=[];let a=0;lams.forEach(v=>{a+=v/n;cum.push(a)});
 const pt=[num('pt1',2),num('pt2',1),num('pt3',0)].map(v=>Math.round(v));let hit=0;const A=[],B=[];
 for(let r=0;r<R;r++){const k=[0,0,0];for(let i=0;i<n;i++){const u=Math.random();if(u<cum[0])k[0]++;else if(u<cum[1])k[1]++;else if(u<cum[2])k[2]++}
  if(k[0]===pt[0]&&k[1]===pt[1]&&k[2]===pt[2])hit++;A.push(k[0]);B.push(k[1])}
 const m=a=>a.reduce((s,v)=>s+v,0)/a.length,ma=m(A),mb=m(B),va=A.reduce((s,v)=>s+(v-ma)**2,0)/R,cov=A.reduce((s,v,i)=>s+(v-ma)*(B[i]-mb),0)/R;
 $('#mcOut').innerHTML=`${R} runs of throwing n = ${n} balls into 4 boxes: mean of N<sub>1</sub> = ${ma.toFixed(3)} (λ<sub>1</sub> = ${lams[0]}), variance ${va.toFixed(3)} (Poisson: ${lams[0]}), covariance(N<sub>1</sub>, N<sub>2</sub>) = ${cov.toFixed(3)} (exact ${(-lams[0]*lams[1]/n).toFixed(3)}, → 0), P(N = (${pt.join(', ')})) ≈ ${(hit/R).toFixed(4)} (exact multinomial ${fmt(Math.exp(logMulti(n,pt,lams)))}).`;
};

/* =================================================================
   PART 3 – Markov and Chebyshev
   ================================================================= */
const poisSample=m=>{const L=Math.exp(-m);let p=1,k=0;do{k++;p*=Math.random()}while(p>L);return k-1};
const DIST={
 exp:{name:'Exponential(1)',mu:1,sd:1,abs:1,m4:9,draw:()=>-Math.log(1-Math.random())},
 unif:{name:'Uniform(0,1)',mu:.5,sd:Math.sqrt(1/12),abs:.5,m4:1/80,draw:Math.random},
 norm:{name:'Normal(0,1)',mu:0,sd:1,abs:Math.sqrt(2/Math.PI),m4:3,draw:randn},
 pois:{name:'Poisson(3)',mu:3,sd:Math.sqrt(3),abs:3,m4:30,draw:()=>poisSample(3)},
 par:{name:'Pareto(α=3, x<sub>m</sub>=1)',mu:1.5,sd:Math.sqrt(.75),abs:1.5,m4:Infinity,draw:()=>Math.pow(1-Math.random(),-1/3)},
 ext:{name:'three-point {−1, 0, 1} with probabilities 1/8, 3/4, 1/8',mu:0,sd:.5,abs:.25,m4:.25,draw:()=>{const u=Math.random();return u<.125?-1:u<.25?1:0}}};
function run3(){
 const D=DIST[$('#dist').value],N=200000,xs=Array.from({length:N},D.draw);
 const dev=xs.map(x=>Math.abs(x-D.mu)/D.sd).sort((a,b)=>a-b),ab=xs.map(Math.abs).sort((a,b)=>a-b);
 const tail=(arr,v)=>{let lo=0,hi=arr.length;while(lo<hi){const m=(lo+hi)>>1;if(arr[m]<v-1e-12)lo=m+1;else hi=m}return(arr.length-lo)/arr.length};
 $('#tabC').innerHTML=[1,1.5,2,3,4,5,6].map(k=>{const e=tail(dev,k),b=1/(k*k),b4=Math.min(1,D.m4/(D.sd**4*k**4));
  return`<tr><td>${k}</td><td>${fmt(e)}</td><td>${fmt(Math.min(1,b))}</td><td>${fmt(b4)}</td><td>${e<=Math.min(b,1)+.002?'✓':'✗'}${Math.abs(e-b)<.002?' (equality)':''}</td></tr>`}).join('');
 $('#tabM').innerHTML=[1,2,3,4,5,6].map(c=>{const a=c*D.abs,e=tail(ab,a),b=Math.min(1,D.abs/a);
  return`<tr><td>${c}·E|X| = ${fmt(a)}</td><td>${fmt(e)}</td><td>${fmt(b)}</td><td>${e<=b+.002?'✓':'✗'}${Math.abs(e-b)<.002?' (equality)':''}</td></tr>`}).join('');
 const ks=[...Array(23)].map((_,i)=>1+i*.25),f=frame($('#tailPlot'),1,6.5,0,1,lin(1,6.5),lin(0,1)),c=f.c,cols=[css('--acc2'),css('--acc'),css('--ink')];
 const curve=(fn,col,dash)=>{c.strokeStyle=col;c.lineWidth=2;c.setLineDash(dash||[]);c.beginPath();ks.forEach((k,i)=>i?c.lineTo(f.X(k),f.Y(fn(k))):c.moveTo(f.X(k),f.Y(fn(k))));c.stroke()};
 curve(k=>tail(dev,k),cols[0]);curve(k=>Math.min(1,1/(k*k)),cols[1],[6,4]);if(isFinite(D.m4))curve(k=>Math.min(1,D.m4/(D.sd**4*k**4)),cols[2],[2,3]);
 f.done();legend(f,['P(|X−μ| ≥ kσ)','Chebyshev 1/k²','4th-moment bound'],cols);
 $('#dTxt').innerHTML=`${D.name}: μ = ${fmt(D.mu)}, σ = ${fmt(D.sd)}, E|X| = ${fmt(D.abs)}. Probabilities estimated from ${N.toLocaleString()} draws.`;
}
$('#dist').onchange=run3;$('#go3').onclick=run3;

route();run1();run2();run3();
