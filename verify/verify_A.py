#!/usr/bin/env python3
"""验证器甲: 只用标准库 Fraction. 逐对核对证书里给出的分离平面, 并核对所有顶点在立方体内."""
import json,sys
from fractions import Fraction as F
d=json.load(open(sys.argv[1])); n=d['n']; D=int(d['D']); H=F(int(d['H'][0]),int(d['H'][1])); T=((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))
assert len(d['q'])==len(d['c'])==n
def verts(q,c):
    w,x,y,z=map(int,q); N=w*w+x*x+y*y+z*z; assert N>0
    R=((w*w+x*x-y*y-z*z,2*(x*y-w*z),2*(x*z+w*y)),(2*(x*y+w*z),w*w-x*x+y*y-z*z,2*(y*z-w*x)),(2*(x*z-w*y),2*(y*z+w*x),w*w-x*x-y*y+z*z))
    for a in range(3):                          # R/N 精确正交
        for b in range(3): assert sum(R[a][k]*R[b][k] for k in range(3))==(N*N if a==b else 0)
    return [tuple(F(int(c[k]),D)+F(sum(R[k][l]*t[l] for l in range(3)),N) for k in range(3)) for t in T]
V=[verts(q,c) for q,c in zip(d['q'],d['c'])]
for v in V:                                     # 棱长平方恰为 8 (放大 2sqrt2 倍的单位正四面体)
    for a in range(4):
        for b in range(a): assert sum((v[a][k]-v[b][k])**2 for k in range(3))==8
assert all(-H<=x<=H for v in V for p in v for x in p),'出界'
seen=set(); bd=int(d['plane_b_den']); mg=None
for p in d['planes']:
    i,j=int(p[0]),int(p[1]); a=tuple(map(int,p[2:5])); b=F(int(p[5]),bd); assert 0<=i<j<n and any(a)
    hi=max(sum(a[k]*u[k] for k in range(3)) for u in V[i]); lo=min(sum(a[k]*u[k] for k in range(3)) for u in V[j]); assert hi<=b<=lo and hi<lo,('重叠',i,j); seen.add((i,j)); g=float(lo-hi)/sum(x*x for x in a)**.5/8**.5; mg=g if mg is None else min(mg,g)
assert len(seen)==n*(n-1)//2,'缺少配对'
s2=H*H/2                                        # s^2
k=10**10; r=int(float(H)/2**.5*k)-3
while F(r,k)**2<s2: r+=1
print('验证器甲 通过: n=%d, 配对 %d, s^2 = H^2/2 精确, s <= %s, 最小间隙 %.2e'%(n,len(seen),'%d.%010d'%divmod(r,k),mg))
if len(sys.argv)>2:
    rec=F(sys.argv[2]); assert s2<rec*rec; print('  严格小于纪录 %s: 是; 改进至少万分之一: %s; 相对改进约 %.4f%%'%(sys.argv[2],s2<=(rec*(1-F(1,10000)))**2,100*(1-(float(s2)**.5)/float(rec))))
