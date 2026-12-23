// 验证器乙: Node BigInt, 不读取证书里的平面, 自己用分离轴定理 (4+4 面法向 + 36 棱叉积) 在整数上精确判定
const fs=require('fs');const d=JSON.parse(fs.readFileSync(process.argv[2],'utf8'));const n=d.n,D=BigInt(d.D),[Hn,Hd]=d.H.map(BigInt);
const cr=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],dt=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2],sb=(a,b)=>[a[0]-b[0],a[1]-b[1],a[2]-b[2]];
// 用 v -> q v q* (四元数乘法) 旋转, 与甲的矩阵写法不同; 每个物体公分母 N*D
const qm=(a,b)=>[a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]];
const T=[[1n,1n,1n],[1n,-1n,-1n],[-1n,1n,-1n],[-1n,-1n,1n]];const B=[];
for(let i=0;i<n;i++){const q=d.q[i].map(BigInt),c=d.c[i].map(BigInt),N=q.reduce((s,x)=>s+x*x,0n),qc=[q[0],-q[1],-q[2],-q[3]];
 const r=T.map(t=>qm(qm(q,[0n,...t]),qc)); r.forEach(x=>{if(x[0]!==0n)throw 'quat'}); const R=r.map(x=>x.slice(1)); // 真实顶点 = c/D + R/N
 const P=R.map(x=>[0,1,2].map(k=>c[k]*N+x[k]*D)),den=N*D; for(const p of P)for(const x of p){const a=x<0n?-x:x;if(a*Hd>Hn*den)throw '出界 '+i}
 const e=[];for(let a=0;a<4;a++)for(let b=0;b<a;b++)e.push(sb(R[a],R[b])); const f=[[0,1,2],[0,1,3],[0,2,3],[1,2,3]].map(t=>cr(sb(R[t[1]],R[t[0]]),sb(R[t[2]],R[t[0]]))); B.push({P,den,e,f})}
let pairs=0,byFace=0;const mm=(P,a)=>{let lo=null,hi=null;for(const p of P){const v=dt(p,a);if(lo===null||v<lo)lo=v;if(hi===null||v>hi)hi=v}return[lo,hi]};
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const A=B[i],C=B[j];let ok=false,k=0;const test=a=>{if(a[0]===0n&&a[1]===0n&&a[2]===0n)return false;const[l1,h1]=mm(A.P,a),[l2,h2]=mm(C.P,a);return h1*C.den<=l2*A.den||h2*A.den<=l1*C.den};
 for(const a of A.f.concat(C.f)){if(test(a)){ok=true;byFace++;break}} if(!ok)outer:for(const x of A.e)for(const y of C.e)if(test(cr(x,y))){ok=true;break outer} if(!ok)throw '重叠 '+i+','+j; pairs++}
// s = H/sqrt2 的十进制上界
const k=10n**12n;let lo=0n,hi=100n*k;while(lo<hi){const m=(lo+hi)/2n;if(2n*m*m*Hd*Hd>=Hn*Hn*k*k)hi=m;else lo=m+1n}const s=(lo/k)+'.'+(lo%k).toString().padStart(12,'0');
console.log(`验证器乙 通过: n=${n}, 配对 ${pairs} (面分离 ${byFace}, 棱棱分离 ${pairs-byFace}), s <= ${s}`);
