const $=s=>document.querySelector(s);
const css=n=>getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const fmt=x=>!isFinite(x)?'–':x===0?'0':Math.abs(x)>=1e5||Math.abs(x)<1e-3?x.toExponential(3):x.toPrecision(5).replace(/\.?0+$/,'').replace(/\.?0+e/,'e');
const lin=(a,b,k=4)=>[...Array(k+1)].map((_,i)=>{const v=a+(b-a)*i/k;return[v,fmt(+v.toPrecision(3))]});
let spare=null;
function randn(){if(spare!==null){const s=spare;spare=null;return s}let u=0;while(!u)u=Math.random();const r=Math.sqrt(-2*Math.log(u)),a=2*Math.PI*Math.random();spare=r*Math.sin(a);return r*Math.cos(a)}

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

/* ---------- datasets ---------- */
const AN={x:[10,8,13,9,11,14,6,4,12,7,5],x4:[8,8,8,8,8,8,8,19,8,8,8],
 y1:[8.04,6.95,7.58,8.81,8.33,9.96,7.24,4.26,10.84,4.82,5.68],y2:[9.14,8.14,8.74,8.77,9.26,8.10,6.13,3.10,9.13,7.26,4.74],
 y3:[7.46,6.77,12.74,7.11,7.81,8.84,6.08,5.39,8.15,6.42,5.73],y4:[6.58,5.76,7.71,8.84,8.47,7.04,5.25,12.50,5.56,7.91,6.89]};
const rows=(xs,ys)=>xs.map((x,i)=>x.toFixed(2)+','+ys[i].toFixed(2)).join('\n');
const MK={
 lin:()=>{const x=[...Array(60)].map(()=>10*Math.random());return rows(x,x.map(v=>2+.8*v+1.5*randn()))},
 none:()=>{const x=[...Array(60)].map(()=>10*Math.random());return rows(x,x.map(()=>5+2*randn()))},
 quad:()=>{const x=[...Array(60)].map(()=>6*Math.random()-3);return rows(x,x.map(v=>v*v+.2*randn()))},
 circle:()=>{const t=[...Array(60)].map(()=>2*Math.PI*Math.random());return rows(t.map(v=>Math.cos(v)+.03*randn()),t.map(v=>Math.sin(v)+.03*randn()))},
 an1:()=>rows(AN.x,AN.y1),an2:()=>rows(AN.x,AN.y2),an3:()=>rows(AN.x,AN.y3),an4:()=>rows(AN.x4,AN.y4)};

function parse(text){
 const pts=[];let skipped=0;
 text.split(/\r?\n/).forEach((l,i)=>{if(!l.trim())return;const p=l.trim().split(/[,;\s]+/).map(Number);
  if(p.length>=2&&isFinite(p[0])&&isFinite(p[1])&&l.trim().split(/[,;\s]+/)[0]!==''){pts.push([p[0],p[1]])}else if(i>0)skipped++});
 return{pts,skipped};
}

/* ---------- the computation ---------- */
function compute(pts){
 const n=pts.length,mx=pts.reduce((s,p)=>s+p[0],0)/n,my=pts.reduce((s,p)=>s+p[1],0)/n;
 let sxx=0,syy=0,sxy=0,Sx=0,Sy=0,Sxx2=0,Sxy2=0;
 pts.forEach(([x,y])=>{sxx+=(x-mx)**2;syy+=(y-my)**2;sxy+=(x-mx)*(y-my);Sx+=x;Sy+=y;Sxx2+=x*x;Sxy2+=x*y});
 const vx=sxx/(n-1),vy=syy/(n-1),cxy=sxy/(n-1),sx=Math.sqrt(vx),sy=Math.sqrt(vy);
 const r=cxy/(sx*sy),b=cxy/vx,a=my-b*mx,b2=cxy/vy,a2=mx-b2*my;
 // normal equations  [n Σx; Σx Σx²][a b]ᵀ = [Σy Σxy]ᵀ  solved by Cramer's rule
 const det=n*Sxx2-Sx*Sx,aN=(Sy*Sxx2-Sx*Sxy2)/det,bN=(n*Sxy2-Sx*Sy)/det;
 return{n,mx,my,sxx,syy,sxy,vx,vy,cxy,sx,sy,r,a,b,a2,b2,aN,bN,sse:syy-sxy*sxy/sxx};
}
let M=null,view=null;
function analyse(){
 const{pts,skipped}=parse($('#data').value),msg=$('#msg');
 if(pts.length<3){msg.textContent='Need at least three (x, y) pairs, one per line.';$('#results').hidden=true;return}
 M=compute(pts);M.pts=pts;
 if(!(M.vx>0)||!(M.vy>0)){msg.textContent='x or y is constant: correlation and one of the regressions are undefined.';$('#results').hidden=true;return}
 $('#results').hidden=false;msg.textContent=`${pts.length} points${skipped?`, ${skipped} lines skipped`:''}. Click on the plot to add a point.`;
 $('#st').innerHTML=`<tr><th>n</th><th>mean x</th><th>mean y</th><th>s<sub>x</sub></th><th>s<sub>y</sub></th><th>cov(x, y)</th><th>r</th><th>r²</th></tr>
  <tr><td>${M.n}</td><td>${fmt(M.mx)}</td><td>${fmt(M.my)}</td><td>${fmt(M.sx)}</td><td>${fmt(M.sy)}</td><td>${fmt(M.cxy)}</td><td><b>${fmt(M.r)}</b></td><td>${fmt(M.r*M.r)}</td></tr>`;
 const geo=Math.sign(M.b)*Math.sqrt(M.b*M.b2);
 $('#verify').textContent=
`line 1, y on x :  y = a + b·x      b = cov/s_x² = ${fmt(M.b)}     a = ȳ − b·x̄ = ${fmt(M.a)}
line 2, x on y :  x = a' + b'·y    b' = cov/s_y² = ${fmt(M.b2)}     a' = x̄ − b'·ȳ = ${fmt(M.a2)}

b · b'            = ${fmt(M.b*M.b2)}
r²                = ${fmt(M.r*M.r)}
sign(b)·√(b·b')   = ${fmt(geo)}
r                 = ${fmt(M.r)}
|difference|      = ${(Math.abs(geo-M.r)).toExponential(2)}      → r is the geometric mean of b and b', with their common sign

line 2 written as y on x has slope 1/b' = ${fmt(1/M.b2)}; compare with b = ${fmt(M.b)}.
The ratio b / (1/b') = ${fmt(M.b*M.b2)} = r²: the two lines coincide only if |r| = 1.

normal equations (Cramer's rule): a = ${fmt(M.aN)}, b = ${fmt(M.bN)}   (same as above: |Δb| = ${Math.abs(M.bN-M.b).toExponential(1)})
residual sum of squares at the optimum: ${fmt(M.sse)}  =  (n−1)·s_y²·(1 − r²) = ${fmt((M.n-1)*M.vy*(1-M.r*M.r))}`;
 // user line sliders (parameterised by slope and height at the mean)
 const R=2*(Math.abs(M.b)+M.sy/M.sx),Hh=3*M.sy;
 Object.assign($('#ub'),{min:M.b-R,max:M.b+R,step:R/100,value:M.b});Object.assign($('#uc'),{min:M.my-Hh,max:M.my+Hh,step:Hh/100,value:M.my});
 user();draw();
}
function user(){
 if(!M)return;const b=+$('#ub').value,c=+$('#uc').value,a=c-b*M.mx;
 $('#ubv').textContent=fmt(b);$('#ucv').textContent=fmt(a);
 const sse=M.pts.reduce((s,[x,y])=>s+(y-a-b*x)**2,0),extra=M.n*(c-M.my)**2+(b-M.b)**2*M.sxx;
 $('#uOut').innerHTML=`Your line: y = ${fmt(a)} + ${fmt(b)}·x. Residual sum of squares <b>${fmt(sse)}</b> versus the minimum ${fmt(M.sse)}. The excess ${fmt(sse-M.sse)} equals n(c − ȳ)² + (b − b̂)²·S<sub>xx</sub> = ${fmt(extra)}, a sum of squares, so it can never be negative: the least-squares line is the minimum.`;
 draw();
}
function draw(){
 if(!M)return;const P=M.pts,xs=P.map(p=>p[0]),ys=P.map(p=>p[1]);
 let x0=Math.min(...xs),x1=Math.max(...xs),y0=Math.min(...ys),y1=Math.max(...ys);
 const px=(x1-x0)*.1||1,py=(y1-y0)*.1||1;x0-=px;x1+=px;y0-=py;y1+=py;
 const cv=$('#plot'),f=frame(cv,x0,x1,y0,y1,lin(x0,x1),lin(y0,y1));view={x0,x1,y0,y1,L:f.L,R:f.R,T:f.T,B:f.B};
 const c=f.c,cols=[css('--acc'),css('--acc2'),css('--ink')];
 c.fillStyle=css('--ink');c.globalAlpha=.7;P.forEach(([x,y])=>{c.beginPath();c.arc(f.X(x),f.Y(y),3.2,0,7);c.fill()});c.globalAlpha=1;
 const seg=(xa,ya,xb,yb,col,dash)=>{c.strokeStyle=col;c.lineWidth=2;c.setLineDash(dash||[]);c.beginPath();c.moveTo(f.X(xa),f.Y(ya));c.lineTo(f.X(xb),f.Y(yb));c.stroke();c.setLineDash([])};
 seg(x0,M.a+M.b*x0,x1,M.a+M.b*x1,cols[0]);                       // y on x
 seg(M.a2+M.b2*y0,y0,M.a2+M.b2*y1,y1,cols[1]);                   // x on y
 const ub=+$('#ub').value,uc=+$('#uc').value;seg(x0,uc+ub*(x0-M.mx),x1,uc+ub*(x1-M.mx),cols[2],[6,4]);
 c.fillStyle=css('--acc');c.beginPath();c.arc(f.X(M.mx),f.Y(M.my),5,0,7);c.fill();
 f.done();legend(f,['y on x','x on y','your line'],cols);
}
$('#plot').onclick=e=>{
 if(!view)return;const cv=$('#plot'),r=cv.getBoundingClientRect(),px=(e.clientX-r.left)*cv.width/r.width,py=(e.clientY-r.top)*cv.height/r.height;
 const x=view.x0+(px-view.L)/(cv.width-view.L-view.R)*(view.x1-view.x0),y=view.y0+(cv.height-view.B-py)/(cv.height-view.B-view.T)*(view.y1-view.y0);
 if(px<view.L||px>cv.width-view.R||py<view.T||py>cv.height-view.B)return;
 const d=$('#data');d.value=d.value.replace(/\s*$/,'')+'\n'+x.toFixed(2)+','+y.toFixed(2);$('#preset').value='own';analyse();
};
$('#data').oninput=()=>{$('#preset').value='own';analyse()};
function load(){const k=$('#preset').value;if(k==='own')return analyse();$('#data').value=MK[k]();analyse()}
$('#preset').onchange=load;$('#again').onclick=load;
$('#ub').oninput=user;$('#uc').oninput=user;
$('#snap').onclick=()=>{$('#ub').value=M.b;$('#uc').value=M.my;user()};

/* ---------- lab: distribution of r for independent and dependent pairs ---------- */
function pearson(x,y){const n=x.length,mx=x.reduce((a,b)=>a+b)/n,my=y.reduce((a,b)=>a+b)/n;let s=0,p=0,q=0;for(let i=0;i<n;i++){s+=(x[i]-mx)*(y[i]-my);p+=(x[i]-mx)**2;q+=(y[i]-my)**2}return s/Math.sqrt(p*q)}
const GEN={ind:x=>randn(),sq:x=>x*x,lin:x=>x+randn()};
function lab(){
 const kind=$('#labModel').value,n=Math.max(5,Math.min(500,Math.round(+$('#labN').value)||30)),B=3000,rs=[];
 for(let b=0;b<B;b++){const x=[...Array(n)].map(randn),y=x.map(GEN[kind]);rs.push(pearson(x,y))}
 const m=rs.reduce((a,b)=>a+b)/B,sd=Math.sqrt(rs.reduce((a,b)=>a+(b-m)**2,0)/B);
 // histogram of r
 const bins=40,cnt=Array(bins).fill(0);rs.forEach(r=>cnt[Math.min(bins-1,Math.floor((r+1)/2*bins))]++);
 const dens=cnt.map(c=>c/(B*2/bins)),ym=Math.max(...dens)*1.1,f=frame($('#labHist'),-1,1,0,ym,lin(-1,1),lin(0,ym,3));
 f.c.fillStyle=css('--acc2');f.c.globalAlpha=.6;dens.forEach((d,i)=>f.c.fillRect(f.X(-1+i*2/bins),f.Y(d),f.X(-1+(i+1)*2/bins)-f.X(-1+i*2/bins)-1,f.Y(0)-f.Y(d)));
 f.c.globalAlpha=1;f.c.strokeStyle=css('--acc');f.c.lineWidth=2;f.c.setLineDash([5,4]);f.c.beginPath();f.c.moveTo(f.X(0),f.Y(0));f.c.lineTo(f.X(0),f.Y(ym));f.c.stroke();f.done();
 // one sample as a scatter plot
 const x=[...Array(Math.min(n,300))].map(randn),y=x.map(GEN[kind]),x0=Math.min(...x)-.3,x1=Math.max(...x)+.3,y0=Math.min(...y)-.3,y1=Math.max(...y)+.3;
 const g=frame($('#labScatter'),x0,x1,y0,y1,lin(x0,x1),lin(y0,y1));g.c.fillStyle=css('--ink');g.c.globalAlpha=.6;x.forEach((v,i)=>{g.c.beginPath();g.c.arc(g.X(v),g.Y(y[i]),2.6,0,7);g.c.fill()});g.done();
 $('#labOut').innerHTML=`${B} samples of size ${n}: mean of r = <b>${m.toFixed(3)}</b>, standard deviation of r = <b>${sd.toFixed(3)}</b>${kind==='ind'?` (rule of thumb for independent data: 1/√(n−1) = ${(1/Math.sqrt(n-1)).toFixed(3)})`:''}.`;
}
['labModel','labN'].forEach(id=>$('#'+id).onchange=lab);$('#labGo').onclick=lab;

$('#preset').value='an1';load();lab();
