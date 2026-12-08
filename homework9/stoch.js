const $=s=>document.querySelector(s);
const css=n=>getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const clamp=(v,a,b,d)=>Math.min(b,Math.max(a,Math.round(v)||d));
const fmt=x=>!isFinite(x)?'–':x===0?'0':Math.abs(x)>=1e5||Math.abs(x)<1e-3?x.toExponential(3):+x.toPrecision(5)+'';
const lin=(a,b,k=4)=>[...Array(k+1)].map((_,i)=>{const v=a+(b-a)*i/k;return[v,fmt(+v.toPrecision(3))]});
const mean=a=>a.reduce((s,v)=>s+v,0)/a.length;
const variance=a=>{const m=mean(a);return a.reduce((s,v)=>s+(v-m)**2,0)/(a.length-1)};
let spare=null;
function randn(){if(spare!==null){const s=spare;spare=null;return s}let u=0;while(!u)u=Math.random();const r=Math.sqrt(-2*Math.log(u)),a=2*Math.PI*Math.random();spare=r*Math.sin(a);return r*Math.cos(a)}
function lgam(x){const c=[76.18009172947146,-86.50532032941677,24.01409824083091,-1.231739572450155,.1208650973866179e-2,-.5395239384953e-5];
 let y=x,t=x+5.5;t-=(x+.5)*Math.log(t);let s=1.000000000190015;for(const v of c)s+=v/++y;return-t+Math.log(2.5066282746310005*s/x)}

function route(){const h=location.hash,k=h==='#ex2'?2:h==='#cs'?3:1;
 ['ex1','ex2','cs'].forEach((id,i)=>$('#'+id).hidden=i+1!==k);['l1','l2','l3'].forEach((id,i)=>$('#'+id).className=i+1===k?'on':'')}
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

/* =================================================================
   EXERCISE 1 – Poisson process
   ================================================================= */
function poisson(mu){let n=0;while(mu>0){const m=Math.min(mu,30);mu-=m;const L=Math.exp(-m);let p=1,k=0;do{k++;p*=Math.random()}while(p>L);n+=k-1}return n}
// three ways to produce the arrival times on [0, T]; the page then measures everything from the arrival times only
function simPath(method,lam,T){
 const t=[];
 if(method==='slice'){                                   // the definition: P(arrival in a tiny slice dt) = lam·dt, slices independent
  const dt=Math.min(.001,.02/lam),p=lam*dt,n=Math.floor(T/dt);for(let i=0;i<n;i++)if(Math.random()<p)t.push((i+.5)*dt)}
 else if(method==='exp'){let s=0;for(;;){s+=-Math.log(1-Math.random())/lam;if(s>T)break;t.push(s)}}   // iid exponential gaps
 else{const N=poisson(lam*T);for(let i=0;i<N;i++)t.push(T*Math.random());t.sort((a,b)=>a-b)}          // N ~ Poisson(lam T), then uniform order statistics
 return t;
}
const erlangCdf=(x,k,l)=>{let s=0,t=1;for(let j=0;j<k;j++){if(j)t*=l*x/j;s+=t}return 1-Math.exp(-l*x)*s};
const erlangPdf=(x,k,l)=>x<=0?0:Math.exp(k*Math.log(l)+(k-1)*Math.log(x)-l*x-lgam(k));
function ks(data,F){const s=[...data].sort((a,b)=>a-b),n=s.length;let d=0;s.forEach((x,i)=>{const f=F(x);d=Math.max(d,Math.abs((i+1)/n-f),Math.abs(i/n-f))});return d}
function histPlot(cv,data,pdf){
 const hi=Math.max(...data)*1.02,bins=30,w=hi/bins,cnt=Array(bins).fill(0);data.forEach(v=>cnt[Math.min(bins-1,Math.floor(v/w))]++);
 const dens=cnt.map(c=>c/(data.length*w));let ym=Math.max(...dens);for(let i=1;i<=100;i++)ym=Math.max(ym,pdf(hi*i/100));ym*=1.1;
 const f=frame(cv,0,hi,0,ym,lin(0,hi),lin(0,ym,3)),c=f.c;
 c.fillStyle=css('--acc2');c.globalAlpha=.6;dens.forEach((d,i)=>c.fillRect(f.X(i*w),f.Y(d),f.X((i+1)*w)-f.X(i*w)-1,f.Y(0)-f.Y(d)));
 c.globalAlpha=1;c.strokeStyle=css('--acc');c.lineWidth=2;c.beginPath();
 for(let i=0;i<=200;i++){const x=hi*i/200;i?c.lineTo(f.X(x),f.Y(pdf(x))):c.moveTo(f.X(x),f.Y(pdf(x)))}c.stroke();f.done();
}
function run1(){
 const lam=+$('#lam').value>0?+$('#lam').value:2,T=clamp(+$('#T').value,5,500,20),m=clamp(+$('#m').value,20,1000,300),method=$('#meth').value;
 const K=Math.max(2,Math.floor(lam*T/2)),kk=clamp(+$('#kk').value,1,K,5),tw=+$('#tw').value>0?+$('#tw').value:5;
 $('#kTxt').textContent=K;
 const paths=[],gaps=[],Sk=[],counts=[];let dropped=0;
 for(let j=0;j<m;j++){
  const t=simPath(method,lam,T);paths.push(t);
  if(t.length>=K){for(let i=0;i<K;i++)gaps.push(t[i]-(i?t[i-1]:0));Sk.push(t[kk-1])}else dropped++;
  const W=Math.floor(T/tw),cn=Array(W).fill(0);t.forEach(v=>{const i=Math.floor(v/tw);if(i<W)cn[i]++});counts.push(...cn);
 }
 // sample paths N(t)
 const maxN=Math.max(...paths.slice(0,5).map(p=>p.length))+1,f=frame($('#paths'),0,T,0,maxN,lin(0,T),lin(0,maxN)),cols=[css('--acc'),css('--acc2'),css('--ink'),css('--mute'),css('--line')];
 paths.slice(0,5).forEach((p,k)=>{f.c.strokeStyle=cols[k];f.c.lineWidth=1.5;f.c.beginPath();f.c.moveTo(f.X(0),f.Y(0));p.forEach((t,i)=>{f.c.lineTo(f.X(t),f.Y(i));f.c.lineTo(f.X(t),f.Y(i+1))});f.c.lineTo(f.X(T),f.Y(p.length));f.c.stroke()});f.done();
 histPlot($('#gapPlot'),gaps,x=>lam*Math.exp(-lam*x));
 histPlot($('#skPlot'),Sk,x=>erlangPdf(x,kk,lam));
 // counts in windows of length tw: bars for the data, dots for Poisson(lam*tw)
 const mu=lam*tw,jmax=Math.max(...counts,Math.ceil(mu+4*Math.sqrt(mu)))+1,fr=Array(jmax+1).fill(0);counts.forEach(c=>fr[c]++);
 const pm=j=>Math.exp(-mu+j*Math.log(mu)-lgam(j+1)),ym=Math.max(...fr.map(v=>v/counts.length),...fr.map((_,j)=>pm(j)))*1.15;
 const g=frame($('#cntPlot'),-.5,jmax+.5,0,ym,lin(0,jmax),lin(0,ym,3));
 g.c.fillStyle=css('--acc2');g.c.globalAlpha=.6;fr.forEach((v,j)=>g.c.fillRect(g.X(j-.4),g.Y(v/counts.length),g.X(j+.4)-g.X(j-.4),g.Y(0)-g.Y(v/counts.length)));
 g.c.globalAlpha=1;g.c.fillStyle=css('--acc');fr.forEach((_,j)=>{g.c.beginPath();g.c.arc(g.X(j),g.Y(pm(j)),3.5,0,7);g.c.fill()});g.done();
 // numbers
 const row=(name,emp,th,extra)=>`<tr><td>${name}</td><td>${fmt(emp)}</td><td>${fmt(th)}</td><td>${extra||''}</td></tr>`;
 $('#ex1Tab').innerHTML=
  row(`interarrival: mean (${gaps.length} gaps)`,mean(gaps),1/lam,`KS distance from Exp(λ): <b>${ks(gaps,x=>1-Math.exp(-lam*x)).toFixed(4)}</b>`)+
  row('interarrival: variance',variance(gaps),1/lam**2,'')+
  row(`arrival time S<sub>${kk}</sub>: mean (${Sk.length} paths)`,mean(Sk),kk/lam,`KS distance from Gamma(${kk}, λ): <b>${ks(Sk,x=>erlangCdf(x,kk,lam)).toFixed(4)}</b>`)+
  row(`arrival time S<sub>${kk}</sub>: variance`,variance(Sk),kk/lam**2,'')+
  row(`count in a window of length ${tw}: mean (${counts.length} windows)`,mean(counts),mu,'')+
  row(`count in a window of length ${tw}: variance`,variance(counts),mu,`variance/mean = ${(variance(counts)/mean(counts)).toFixed(3)} (Poisson: 1)`);
 // memorylessness
 const surv=(x)=>gaps.filter(g=>g>x).length,t0=1/lam;
 $('#memTab').innerHTML=[.5,1,2].map(a=>{const s=a/lam,c1=surv(s+t0)/surv(s);return`<tr><td>${fmt(s)}</td><td>${fmt(c1)}</td><td>${fmt(surv(t0)/gaps.length)}</td><td>${fmt(Math.exp(-1))}</td></tr>`}).join('');
 $('#drop').textContent=dropped?`${dropped} of ${m} paths had fewer than ${K} arrivals and were left out of the gap statistics.`:'';
}
['lam','T','m','meth','kk','tw'].forEach(id=>$('#'+id).onchange=run1);$('#go1').onclick=run1;

/* =================================================================
   EXERCISE 2 – parabola instead of a line
   ================================================================= */
function solve(A,b){const n=b.length;A=A.map(r=>r.slice());b=b.slice();
 for(let i=0;i<n;i++){let p=i;for(let r=i+1;r<n;r++)if(Math.abs(A[r][i])>Math.abs(A[p][i]))p=r;[A[i],A[p]]=[A[p],A[i]];[b[i],b[p]]=[b[p],b[i]];
  for(let r=i+1;r<n;r++){const f=A[r][i]/A[i][i];for(let c=i;c<n;c++)A[r][c]-=f*A[i][c];b[r]-=f*b[i]}}
 const x=Array(n).fill(0);for(let i=n-1;i>=0;i--){let s=b[i];for(let c=i+1;c<n;c++)s-=A[i][c]*x[c];x[i]=s/A[i][i]}return x}
// least squares polynomial of degree 1 or 2: normal equations (V'V) beta = V'y, on the standardised variable u = (x - mean)/sd for stability
function polyfit(xs,ys,deg){
 const n=xs.length,mx=mean(xs),sx=Math.sqrt(variance(xs)),u=xs.map(x=>(x-mx)/sx),d=deg+1;
 const A=[...Array(d)].map((_,i)=>[...Array(d)].map((_,j)=>u.reduce((s,v)=>s+v**(i+j),0))),r=[...Array(d)].map((_,i)=>u.reduce((s,v,k)=>s+v**i*ys[k],0));
 const be=solve(A,r),pred=x=>{const v=(x-mx)/sx;return be.reduce((s,b,k)=>s+b*v**k,0)};
 const coef=deg===1?[be[0]-be[1]*mx/sx,be[1]/sx]:[be[0]-be[1]*mx/sx+be[2]*mx*mx/(sx*sx),be[1]/sx-2*be[2]*mx/(sx*sx),be[2]/(sx*sx)];
 const fit=xs.map(pred),sse=ys.reduce((s,y,i)=>s+(y-fit[i])**2,0);
 return{coef,pred,fit,sse};
}
function pearson(x,y){const mx=mean(x),my=mean(y);let s=0,p=0,q=0;for(let i=0;i<x.length;i++){s+=(x[i]-mx)*(y[i]-my);p+=(x[i]-mx)**2;q+=(y[i]-my)**2}return s/Math.sqrt(p*q)}
function betacf(a,b,x){const F=1e-300;let qab=a+b,qap=a+1,qam=a-1,c=1,d=1-qab*x/qap;if(Math.abs(d)<F)d=F;d=1/d;let h=d;
 for(let m=1;m<=300;m++){const m2=2*m;let aa=m*(b-m)*x/((qam+m2)*(a+m2));d=1+aa*d;if(Math.abs(d)<F)d=F;c=1+aa/c;if(Math.abs(c)<F)c=F;d=1/d;h*=d*c;
  aa=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2));d=1+aa*d;if(Math.abs(d)<F)d=F;c=1+aa/c;if(Math.abs(c)<F)c=F;d=1/d;const del=d*c;h*=del;if(Math.abs(del-1)<3e-14)break}return h}
function betai(a,b,x){if(x<=0)return 0;if(x>=1)return 1;const bt=Math.exp(lgam(a+b)-lgam(a)-lgam(b)+a*Math.log(x)+b*Math.log(1-x));return x<(a+1)/(a+b+2)?bt*betacf(a,b,x)/a:1-bt*betacf(b,a,1-x)/b}
function analyse2(xs,ys){
 const n=xs.length,sst=ys.reduce((s,y)=>s+(y-mean(ys))**2,0),L=polyfit(xs,ys,1),Q=polyfit(xs,ys,2);
 const R1=1-L.sse/sst,R2=1-Q.sse/sst,adj1=1-(1-R1)*(n-1)/(n-2),adj2=1-(1-R2)*(n-1)/(n-3);
 const r=pearson(xs,ys),ryf=pearson(ys,Q.fit);
 // partial correlation of y and x² given x: correlate what the line cannot explain in y with what x cannot explain in x²
 const sq=xs.map(v=>v*v),Lq=polyfit(xs,sq,1),pc=pearson(ys.map((y,i)=>y-L.fit[i]),sq.map((v,i)=>v-Lq.fit[i]));
 const nu=n-3,F=Q.sse>1e-12*sst?(L.sse-Q.sse)/(Q.sse/nu):Infinity,p=isFinite(F)?betai(nu/2,.5,nu/(nu+F)):0;
 return{n,sst,L,Q,R1,R2,adj1,adj2,r,ryf,pc,F,p,nu};
}
const AN2={x:[10,8,13,9,11,14,6,4,12,7,5],y:[9.14,8.14,8.74,8.77,9.26,8.10,6.13,3.10,9.13,7.26,4.74]};
const rows2=(xs,ys)=>xs.map((x,i)=>x.toFixed(2)+','+ys[i].toFixed(2)).join('\n');
const U=(a,b,n=40)=>[...Array(n)].map(()=>a+(b-a)*Math.random());
const MK2={
 par:()=>{const x=U(-3,5);return rows2(x,x.map(v=>2-1.5*v+.8*v*v+1.2*randn()))},
 lin:()=>{const x=U(0,10);return rows2(x,x.map(v=>1+.7*v+1.2*randn()))},
 sym:()=>{const x=U(-3,3);return rows2(x,x.map(v=>v*v+.2*randn()))},
 noise:()=>{const x=U(0,10);return rows2(x,x.map(()=>5+2*randn()))},
 an2:()=>rows2(AN2.x,AN2.y)};
let M2=null,view2=null;
function readData(){const pts=[];let sk=0;$('#data2').value.split(/\r?\n/).forEach((l,i)=>{if(!l.trim())return;const p=l.trim().split(/[,;\s]+/).map(Number);if(p.length>=2&&isFinite(p[0])&&isFinite(p[1]))pts.push(p);else if(i>0)sk++});return{pts,sk}}
function run2(){
 const{pts,sk}=readData(),msg=$('#msg2');
 if(pts.length<5||new Set(pts.map(p=>p[0])).size<3){msg.textContent='Need at least five points with at least three different x values.';$('#res2').hidden=true;return}
 const xs=pts.map(p=>p[0]),ys=pts.map(p=>p[1]);M2=analyse2(xs,ys);M2.xs=xs;M2.ys=ys;
 $('#res2').hidden=false;msg.textContent=`${pts.length} points${sk?`, ${sk} lines skipped`:''}. Click on the plot to add a point.`;
 const a=M2,Lc=a.L.coef,Qc=a.Q.coef;
 $('#out2').textContent=
`line      y = ${fmt(Lc[0])} + ${fmt(Lc[1])}·x                          SSE = ${fmt(a.L.sse)}
parabola  y = ${fmt(Qc[0])} + ${fmt(Qc[1])}·x + ${fmt(Qc[2])}·x²     SSE = ${fmt(a.Q.sse)}     vertex at x = ${fmt(-Qc[1]/(2*Qc[2]))}
SST = Σ(y − ȳ)² = ${fmt(a.sst)}

R² = 1 − SSE/SST
  line      R² = ${fmt(a.R1)}    adjusted R² = ${fmt(a.adj1)}
  parabola  R² = ${fmt(a.R2)}    adjusted R² = ${fmt(a.adj2)}

Pearson r between x and y            : ${fmt(a.r)}    r² = ${fmt(a.r*a.r)}   (= line R²: ${Math.abs(a.r*a.r-a.R1)<1e-9?'yes':'no'})
Pearson r between y and fitted ŷ      : ${fmt(a.ryf)}    squared = ${fmt(a.ryf*a.ryf)}   (= parabola R²: ${Math.abs(a.ryf*a.ryf-a.R2)<1e-9?'yes':'no'})
Is the parabola R² equal to r²?       : ${Math.abs(a.R2-a.r*a.r)<1e-9?'yes (the x² term adds nothing here)':'no, difference '+fmt(a.R2-a.r*a.r)}

gain from the x² term: R²(parabola) − R²(line) = ${fmt(a.R2-a.R1)}
partial correlation of y and x² given x : ${fmt(a.pc)};   ρ²·(1 − R²(line)) = ${fmt(a.pc*a.pc*(1-a.R1))}   → identity holds: ${Math.abs(a.pc*a.pc*(1-a.R1)-(a.R2-a.R1))<1e-9?'yes':'no'}
F-test for the x² term: F(1, ${a.nu}) = ${fmt(a.F)}, p-value = ${a.p<1e-4?a.p.toExponential(2):a.p.toFixed(4)}`;
 draw2();
}
function draw2(){
 const a=M2,xs=a.xs,ys=a.ys;let x0=Math.min(...xs),x1=Math.max(...xs),y0=Math.min(...ys),y1=Math.max(...ys);const px=(x1-x0)*.1||1,py=(y1-y0)*.15||1;x0-=px;x1+=px;y0-=py;y1+=py;
 const f=frame($('#plot2'),x0,x1,y0,y1,lin(x0,x1),lin(y0,y1)),c=f.c,cols=[css('--acc'),css('--acc2')];view2={x0,x1,y0,y1,L:f.L,R:f.R,T:f.T,B:f.B};
 c.fillStyle=css('--ink');c.globalAlpha=.7;xs.forEach((x,i)=>{c.beginPath();c.arc(f.X(x),f.Y(ys[i]),3.2,0,7);c.fill()});c.globalAlpha=1;
 const curve=(fn,col)=>{c.strokeStyle=col;c.lineWidth=2;c.beginPath();for(let i=0;i<=200;i++){const x=x0+(x1-x0)*i/200;i?c.lineTo(f.X(x),f.Y(fn(x))):c.moveTo(f.X(x),f.Y(fn(x)))}c.stroke()};
 curve(a.L.pred,cols[1]);curve(a.Q.pred,cols[0]);f.done();legend(f,['parabola','line'],cols);
}
$('#plot2').onclick=e=>{if(!view2)return;const cv=$('#plot2'),r=cv.getBoundingClientRect(),px=(e.clientX-r.left)*cv.width/r.width,py=(e.clientY-r.top)*cv.height/r.height,v=view2;
 if(px<v.L||px>cv.width-v.R||py<v.T||py>cv.height-v.B)return;
 const x=v.x0+(px-v.L)/(cv.width-v.L-v.R)*(v.x1-v.x0),y=v.y0+(cv.height-v.B-py)/(cv.height-v.B-v.T)*(v.y1-v.y0);
 const d=$('#data2');d.value=d.value.replace(/\s*$/,'')+'\n'+x.toFixed(2)+','+y.toFixed(2);$('#preset2').value='own';run2()};
$('#data2').oninput=()=>{$('#preset2').value='own';run2()};
function load2(){const k=$('#preset2').value;if(k==='own')return run2();$('#data2').value=MK2[k]();run2()}
$('#preset2').onchange=load2;$('#again2').onclick=load2;

// pure noise: how much R² do we get "for free"?
function lab2(){
 const n=clamp(+$('#labN').value,6,200,15),B=3000;let s1=0,s2=0,sa=0;
 for(let b=0;b<B;b++){const x=[...Array(n)].map(randn),y=[...Array(n)].map(randn),sst=y.reduce((s,v)=>s+(v-mean(y))**2,0),R1=pearson(x,y)**2,R2=1-polyfit(x,y,2).sse/sst;
  s1+=R1;s2+=R2;sa+=1-(1-R2)*(n-1)/(n-3)}
 $('#lab2Out').innerHTML=`y independent of x, n = ${n}, ${B} samples:<table><tr><th></th><th>average R²</th><th>theory</th></tr><tr><td>line</td><td>${(s1/B).toFixed(4)}</td><td>1/(n−1) = ${(1/(n-1)).toFixed(4)}</td></tr><tr><td>parabola</td><td>${(s2/B).toFixed(4)}</td><td>2/(n−1) = ${(2/(n-1)).toFixed(4)}</td></tr><tr><td>parabola, adjusted R²</td><td>${(sa/B).toFixed(4)}</td><td>0</td></tr></table>`;
}
$('#lab2Go').onclick=lab2;$('#labN').onchange=lab2;

/* =================================================================
   1.B – Cauchy–Schwarz and Hölder
   ================================================================= */
function vec2(){
 const th=+$('#th').value*Math.PI/180,ly=+$('#ly').value,lx=1.5,f=frame($('#vecPlot'),-2.2,2.2,-1.7,1.7,[],[]),c=f.c;
 const arrow=(x,y,col,lab)=>{c.strokeStyle=col;c.fillStyle=col;c.lineWidth=2.5;c.beginPath();c.moveTo(f.X(0),f.Y(0));c.lineTo(f.X(x),f.Y(y));c.stroke();c.beginPath();c.arc(f.X(x),f.Y(y),4,0,7);c.fill();c.font='12px monospace';c.fillText(lab,f.X(x)+6,f.Y(y)-6)};
 const yx=ly*Math.cos(th),yy=ly*Math.sin(th);
 c.strokeStyle=css('--mute');c.lineWidth=2;c.setLineDash([4,4]);c.beginPath();c.moveTo(f.X(yx),f.Y(yy));c.lineTo(f.X(yx),f.Y(0));c.stroke();c.setLineDash([]);
 arrow(lx,0,css('--acc'),'x');arrow(yx,yy,css('--acc2'),'y');f.done();
 const dot=lx*yx;
 $('#vecOut').innerHTML=`‖x‖ = ${lx}, ‖y‖ = ${ly}, angle θ = ${$('#th').value}°<br>x·y = ‖x‖‖y‖cos θ = <b>${fmt(dot)}</b> &nbsp; and &nbsp; ‖x‖‖y‖ = <b>${fmt(lx*ly)}</b> &nbsp; so |x·y| / (‖x‖‖y‖) = |cos θ| = ${Math.abs(Math.cos(th)).toFixed(4)} ≤ 1`;
}
$('#th').oninput=vec2;$('#ly').oninput=vec2;
const norm=(v,p)=>Math.pow(v.reduce((s,a)=>s+Math.abs(a)**p,0),1/p);
const holder=(x,y,p)=>{const q=p/(p-1),l=x.reduce((s,a,i)=>s+Math.abs(a*y[i]),0),r=norm(x,p)*norm(y,q);return{l,r,q}};
function holderLab(){
 const n=clamp(+$('#dim').value,2,500,5),p=+$('#hp').value;$('#hpv').textContent=p.toFixed(1);
 const x=[...Array(n)].map(randn),y=[...Array(n)].map(randn),dot=x.reduce((s,a,i)=>s+a*y[i],0),cs=Math.abs(dot),csr=norm(x,2)*norm(y,2),h=holder(x,y,p);
 $('#holderOut').innerHTML=`<b>Cauchy–Schwarz</b> (random vectors in ℝ<sup>${n}</sup>): |x·y| = ${fmt(cs)} ≤ ‖x‖‖y‖ = ${fmt(csr)} (ratio ${(cs/csr).toFixed(4)}).<br>
 <b>Hölder</b> with p = ${p.toFixed(1)}, q = ${h.q.toFixed(3)}: Σ|x<sub>i</sub>y<sub>i</sub>| = ${fmt(h.l)} ≤ ‖x‖<sub>p</sub>‖y‖<sub>q</sub> = ${fmt(h.r)} (ratio ${(h.l/h.r).toFixed(4)}).`;
}
$('#dim').onchange=holderLab;$('#hp').oninput=holderLab;$('#newv').onclick=holderLab;
$('#stress').onclick=()=>{
 const n=clamp(+$('#dim').value,2,500,5),p=+$('#hp').value,q=p/(p-1);let mc=0,mh=0,viol=0;
 for(let t=0;t<20000;t++){const g=t%2?randn:()=>Math.random()-.5,x=[...Array(n)].map(g),y=[...Array(n)].map(g);
  const a=Math.abs(x.reduce((s,v,i)=>s+v*y[i],0))/(norm(x,2)*norm(y,2)),h=holder(x,y,p),b=h.l/h.r;mc=Math.max(mc,a);mh=Math.max(mh,b);if(a>1+1e-12||b>1+1e-12)viol++}
 // equality case: y = sign(x)|x|^(p-1)  (so that |y|^q is proportional to |x|^p)
 const x=[...Array(n)].map(randn),y=x.map(v=>Math.sign(v)*Math.abs(v)**(p-1)),he=holder(x,y,p),ys=x.map(v=>3*v),ce=Math.abs(x.reduce((s,v,i)=>s+v*ys[i],0))/(norm(x,2)*norm(ys,2));
 $('#stressOut').innerHTML=`20000 random pairs in ℝ<sup>${n}</sup>: largest ratio seen for Cauchy–Schwarz = ${mc.toFixed(5)}, for Hölder (p = ${p.toFixed(1)}) = ${mh.toFixed(5)}, violations: <b>${viol}</b>.<br>
 Equality cases: y = 3x gives C–S ratio ${ce.toFixed(6)}; y<sub>i</sub> = sign(x<sub>i</sub>)|x<sub>i</sub>|<sup>p−1</sup> gives Hölder ratio ${(he.l/he.r).toFixed(6)}.`;
};

/* ---------- init ---------- */
$('#preset2').value='par';
route();run1();load2();lab2();vec2();holderLab();
