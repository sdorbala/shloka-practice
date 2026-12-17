// Voice comparison: MFCC features + DTW. Works in browser and Node.
const Cmp=(()=>{
function fft(re,im){const n=re.length;for(let i=1,j=0;i<n;i++){let b=n>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){[re[i],re[j]]=[re[j],re[i]];[im[i],im[j]]=[im[j],im[i]]}}
for(let len=2;len<=n;len<<=1){const a=-2*Math.PI/len,wr=Math.cos(a),wi=Math.sin(a);for(let i=0;i<n;i+=len){let cr=1,ci=0;for(let k=0;k<len/2;k++){const p=i+k,q=p+len/2,tr=re[q]*cr-im[q]*ci,ti=re[q]*ci+im[q]*cr;re[q]=re[p]-tr;im[q]=im[p]-ti;re[p]+=tr;im[p]+=ti;const t=cr*wr-ci*wi;ci=cr*wi+ci*wr;cr=t}}}}
const mel=f=>2595*Math.log10(1+f/700),imel=m=>700*(10**(m/2595)-1);
function features(x,sr){
  const win=Math.round(sr*0.025),hop=Math.round(sr*0.010);let nfft=1;while(nfft<win)nfft<<=1;
  const NM=26,NC=13,lo=mel(100),hi=mel(Math.min(7000,sr/2-100));
  const pts=Array.from({length:NM+2},(_,i)=>Math.floor((nfft+1)*imel(lo+(hi-lo)*i/(NM+1))/sr));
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
return {features,compare};
})();
if(typeof module!=='undefined')module.exports=Cmp;
