# 浮点解 -> 有理证书. 坐标系放大 2*sqrt2: 四面体顶点=(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1); 立方体 [-H,H]^3 ; 单位棱长下边长 s = H/sqrt2
import sys,pickle,json,math; sys.path.insert(0,'tet'); from fractions import Fraction as F; import numpy as np
from slp import state,polish
n=int(sys.argv[1]); src=sys.argv[2] if len(sys.argv)>2 else 'tet/best/%d.pkl'%n; s,C,q,name=pickle.load(open(src,'rb')); C=C-(C[:,None]*0).sum(1)
for tr in (1e-3,1e-5,1e-7): C,q,s,e,M=polish(C,q,it=60,tr=tr,tol=1e-13)
if len(sys.argv)<=2 and e<1e-7:
    from sweep import save; save(n,(s,s,e,C.copy(),q.copy()),name)      # 精修结果写回库
print('浮点 s=%.10f 最大重叠 %.1e'%(s,e))
Q=2**44; D=2**50; eps=max(2e-10,8*e); W=2*2**.5; V,I,J,A,S=state(C,q)
qi=[[int(round(x*Q)) for x in r] for r in q]; ci=[[int(round(x*W*(1+eps)*D)) for x in r] for r in C]
def Rm(a):
    w,x,y,z=a; N=w*w+x*x+y*y+z*z; return [[F(w*w+x*x-y*y-z*z,N),F(2*(x*y-w*z),N),F(2*(x*z+w*y),N)],[F(2*(x*y+w*z),N),F(w*w-x*x+y*y-z*z,N),F(2*(y*z-w*x),N)],[F(2*(x*z-w*y),N),F(2*(y*z+w*x),N),F(w*w-x*x-y*y+z*z,N)]]
T=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]; VV=[]
for a,c in zip(qi,ci): R=Rm(a); VV.append([[F(c[k],D)+sum(R[k][l]*t[l] for l in range(3)) for k in range(3)] for t in T])
H=max(abs(x) for v in VV for p in v for x in p); Hn=math.ceil(H*10**12); planes=[]
near={(int(i),int(j)):a for i,j,a in zip(I,J,A)}
for i in range(n):
    for j in range(i+1,n):
        a=near.get((i,j)); a=(C[j]-C[i])/np.linalg.norm(C[j]-C[i]) if a is None else a; ai=[int(round(x*2**40)) for x in a]
        lo=min(sum(ai[k]*p[k] for k in range(3)) for p in VV[j]); hi=max(sum(ai[k]*p[k] for k in range(3)) for p in VV[i]); assert lo>hi,(i,j,float(lo-hi)); b=(lo+hi)/2; bi=math.floor(b*2**20); assert hi<F(bi,2**20)<lo or hi<=F(bi,2**20)<=lo; planes.append([i,j]+ai+[bi])
out=dict(说明='n 个单位棱长正四面体装入立方体. 坐标放大 2*sqrt(2) 倍; 顶点 = c/D + R(q)*t; 立方体 [-H,H]^3; 单位棱长时立方体边长 s = H/sqrt(2)',n=n,D=str(D),H=[str(Hn),str(10**12)],q=[[str(x) for x in r] for r in qi],c=[[str(x) for x in r] for r in ci],plane_a_scale='任意(齐次)',plane_b_den=str(2**20),planes=[[str(x) for x in p] for p in planes])
f='成果/tetincub_n%d.json'%n; json.dump(out,open(f,'w'),ensure_ascii=False); print(f,'s <= %.10f'%(Hn/1e12/2**.5))
