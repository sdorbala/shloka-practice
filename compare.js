// Voice comparison: MFCC features + DTW. Works in browser and Node.
const Cmp=(()=>{
function fft(re,im){const n=re.length;for(let i=1,j=0;i<n;i++){let b=n>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){[re[i],re[j]]=[re[j],re[i]];[im[i],im[j]]=[im[j],im[i]]}}
for(let len=2;len<=n;len<<=1){const a=-2*Math.PI/len,wr=Math.cos(a),wi=Math.sin(a);for(let i=0;i<n;i+=len){let cr=1,ci=0;for(let k=0;k<len/2;k++){const p=i+k,q=p+len/2,tr=re[q]*cr-im[q]*ci,ti=re[q]*ci+im[q]*cr;re[q]=re[p]-tr;im[q]=im[p]-ti;re[p]+=tr;im[p]+=ti;const t=cr*wr-ci*wi;ci=cr*wi+ci*wr;cr=t}}}}
const mel=f=>2595*Math.log10(1+f/700),imel=m=>700*(10**(m/2595)-1);
function features(x,sr,warp=1){
  const win=Math.round(sr*0.025),hop=Math.round(sr*0.010);let nfft=1;while(nfft<win)nfft<<=1;
  const NM=26,NC=13,lo=mel(100),hi=mel(Math.min(7000,sr/2-100));
  const pts=Array.from({length:NM+2},(_,i)=>Math.min(nfft/2,Math.floor((nfft+1)*warp*imel(lo+(hi-lo)*i/(NM+1))/sr)));
  const ham=Float32Array.from({length:win},(_,i)=>0.54-0.46*Math.cos(2*Math.PI*i/(win-1)));
  const frames=[],energy=[];
  for(let s=0;s+win<=x.length;s+=hop){
    const re=new Float64Array(nfft),im=new Float64Array(nfft);let e=0;
    for(let i=0;i<win;i++){const v=(x[s+i]-0.97*(s+i>0?x[s+i-1]:0))*ham[i];re[i]=v;e+=x[s+i]*x[s+i]}
    fft(re,im);const pw=new Float64Array(nfft/2+1);for(let k=0;k<=nfft/2;k++)pw[k]=re[k]*re[k]+im[k]*im[k];
    const fb=new Float64Array(NM);for(let m=1;m<=NM;m++){let acc=0;for(let k=pts[m-1];k<pts[m+1];k++){const w=k<pts[m]?(k-pts[m-1])/Math.max(1,pts[m]-pts[m-1]):(pts[m+1]-k)/Math.max(1,pts[m+1]-pts[m]);acc+=w*pw[k]}fb[m-1]=Math.log(acc+1e-10)}
    const c=new Float64Array(NC-1);for(let i=1;i<NC;i++){let a=0;for(let m=0;m<NM;m++)a+=fb[m]*Math.cos(Math.PI*i*(m+0.5)/NM);c[i-1]=a}
    frames.push(c);energy.push(e/win);
  }
  // trim silence (-30 dB from peak, smoothed)
  const mx=Math.max(...energy,1e-12),th=mx*0.001;let a=0,b=energy.length-1;
  while(a<b&&energy[a]<th)a++;while(b>a&&energy[b]<th)b--;
  // keep only voiced-ish frames (drop internal silences)
  const f=[];for(let i=a;i<=b;i++)if(energy[i]>=th)f.push(frames[i]);
  const D=f.length?f[0].length:0,mu=new Float64Array(D),sd=new Float64Array(D);
  for(const v of f)for(let d=0;d<D;d++)mu[d]+=v[d]/f.length;
  for(const v of f)for(let d=0;d<D;d++)sd[d]+=(v[d]-mu[d])**2/f.length;
  for(const v of f)for(let d=0;d<D;d++)v[d]=(v[d]-mu[d])/Math.sqrt(sd[d]+1e-8);
  return {f,dur:(b-a+1)*hop/sr};
}
function dtw(A,B){
  const n=A.length,m=B.length;if(!n||!m)return Infinity;
  let prev=new Float64Array(m+1).fill(Infinity),cur=new Float64Array(m+1);prev[0]=0;
  const band=Math.max(Math.abs(n-m),Math.round(Math.max(n,m)*0.35));
  for(let i=1;i<=n;i++){cur.fill(Infinity);const c0=Math.round(i*m/n);
    for(let j=Math.max(1,c0-band);j<=Math.min(m,c0+band);j++){let d=0;const a=A[i-1],b=B[j-1];for(let k=0;k<a.length;k++)d+=(a[k]-b[k])**2;d=Math.sqrt(d);
      cur[j]=d+Math.min(prev[j],cur[j-1],prev[j-1])}
    [prev,cur]=[cur,prev]}
  return prev[m]/(n+m);
}
// distance between reference features and an attempt
function compare(ref,att){const r=Math.min(ref.dur,att.dur)/Math.max(ref.dur,att.dur);return {dist:dtw(ref.f,att.f),ratio:r}}
// Align a whole recitation to the padas: ref = array of pada features. Returns overall cost and per-pada cost.
function align(refs,att){
  const R=[],seg=[];refs.forEach((r,k)=>{for(const f of r.f){R.push(f);seg.push(k)}});
  const A=att.f,n=R.length,m=A.length;if(!n||!m)return {dist:Infinity,segs:refs.map(()=>Infinity),ratio:0};
  const band=Math.max(Math.abs(n-m),Math.round(Math.max(n,m)*0.35)),W=2*band+1;
  const C=new Float32Array(n*W).fill(Infinity),L=new Float32Array(n*W),dd=new Float32Array(n*W);
  const at=(i,j)=>{const o=j-Math.round(i*m/n)+band;return o<0||o>=W?-1:i*W+o};
  for(let i=0;i<n;i++){const c0=Math.round(i*m/n);
    for(let j=Math.max(0,c0-band);j<=Math.min(m-1,c0+band);j++){const k=at(i,j);let d=0;const a=R[i],b=A[j];for(let q=0;q<a.length;q++)d+=(a[q]-b[q])**2;d=Math.sqrt(d);dd[k]=d;
      if(i===0&&j===0){C[k]=d;L[k]=1;continue}
      let best=Infinity,bl=0;for(const [pi,pj] of [[i-1,j],[i,j-1],[i-1,j-1]]){if(pi<0||pj<0)continue;const q=at(pi,pj);if(q>=0&&C[q]<best){best=C[q];bl=L[q]}}
      C[k]=d+best;L[k]=bl+1}}
  const end=at(n-1,m-1);if(end<0||!isFinite(C[end]))return {dist:Infinity,segs:refs.map(()=>Infinity),ratio:0};
  // backtrack
  const sum=refs.map(()=>0),cnt=refs.map(()=>0),lo=refs.map(()=>Infinity),hi=refs.map(()=>-1);let i=n-1,j=m-1;
  while(true){const k=at(i,j);sum[seg[i]]+=dd[k];cnt[seg[i]]++;lo[seg[i]]=Math.min(lo[seg[i]],j);hi[seg[i]]=Math.max(hi[seg[i]],j);if(i===0&&j===0)break;
    let best=Infinity,bi=i,bj=j;for(const [pi,pj] of [[i-1,j-1],[i-1,j],[i,j-1]]){if(pi<0||pj<0)continue;const q=at(pi,pj);if(q>=0&&C[q]<best){best=C[q];bi=pi;bj=pj}}
    i=bi;j=bj}
  const refDur=refs.reduce((a,r)=>a+r.dur,0);
  return {spans:lo.map((l,k)=>[l,hi[k]]),dist:C[end]/(n+m),segs:sum.map((s,k)=>s/Math.max(1,cnt[k])),ratio:Math.min(refDur,att.dur)/Math.max(refDur,att.dur)};
}
// Split a whole recitation along the alignment and check each piece against every pada.
function whole(refs,att){
  const a=align(refs,att);if(!a.spans)return {pieces:refs.map(()=>({dist:Infinity,rel:Infinity,ratio:0}))};
  const pieces=a.spans.map(([l,h],k)=>{const f=h>=l?att.f.slice(l,h+1):[];
    const d=refs.map(r=>dtw(r.f,f)),others=d.filter((_,q)=>q!==k);
    return {dist:d[k],rel:others.length?d[k]/Math.min(...others):0,ratio:Math.min(f.length,refs[k].f.length)/Math.max(f.length,refs[k].f.length,1)}});
  return {pieces,dist:a.dist};
}
// Vocal-tract-length normalisation: try several frequency warps of the attempt (children's voices sit higher)
// and keep the one that best matches ANY pada, so the choice doesn't favour the expected pada.
const WARPS=[0.9,1,1.1,1.2,1.3,1.4,1.5,1.6];
function bestPada(refs,x,sr){let best=null;for(const w of WARPS){const att=features(x,sr,w);const d=refs.map(r=>compare(r,att));const m=Math.min(...d.map(v=>v.dist));if(!best||m<best.m)best={m,w,att,d}}return best}
function bestWhole(refs,x,sr){
  // pick the warp on the opening (about the first pada) to keep this fast, then align the whole recitation once
  let best=null;const n0=Math.round(refs[0].f.length*1.3);
  for(const w of WARPS){const att=features(x,sr,w);const head={f:att.f.slice(0,n0),dur:0};const d=dtw(refs[0].f,head.f);if(!best||d<best.d)best={d,w,att}}
  return Object.assign(whole(refs,best.att),{warp:best.w})}
return {features,compare,align,whole,bestPada,bestWhole};
})();
if(typeof module!=='undefined')module.exports=Cmp;
