# GPU 引擎 v3: 对称群 + 特殊位置(轴/镜面/中心上的块) + 局部重启. 只产候选, 不作证明
import torch, math, sys, time, pickle, json, os, numpy as np
from gpu3 import V0,N0,E0,rot,dev
from gsym3 import GR,P
Vn=V0.cpu().numpy().astype(float); Pn=P.cpu().numpy().astype(float)
def align(a,b):                                   # 旋转 a->b 的四元数
    a=np.array(a,float); b=np.array(b,float); a/=np.linalg.norm(a); b/=np.linalg.norm(b); c=a@b
    if c<-1+1e-9: t=np.cross(a,[1,0,0]) if abs(a[0])<.9 else np.cross(a,[0,1,0]); t/=np.linalg.norm(t); return np.r_[0,t]
    q=np.r_[1+c,np.cross(a,b)]; return q/np.linalg.norm(q)
def qm(a,b): w,x,y,z=a.unbind(-1); W,X,Y,Z=b.unbind(-1); return torch.stack([w*W-x*X-y*Y-z*Z,w*X+x*W+y*Z-z*Y,w*Y-x*Z+y*W+z*X,w*Z+x*Y-y*X+z*W],-1)
def Rq(q): return rot(torch.tensor(q,dtype=torch.float32,device=dev)[None])[0].cpu().numpy().astype(float)
def classes(name):
    """特殊位置类: dict(proj,u,q0 列表,free theta,orbit 代表元,稳定子)"""
    G=GR[name]; out=[]; seen=[]
    def add(tag,u,proj,q0s,free):
        rng=np.random.default_rng(0); c=proj@rng.uniform(.2,.6,3); th=.37 if free else 0; u=np.array(u,float); u/=np.linalg.norm(u); q=np.r_[math.cos(th/2),math.sin(th/2)*u]
        R=Rq(q)@Rq(q0s[0]); X=c+Vn@R.T; same=lambda A,B: all(min(np.linalg.norm(a-b) for b in B)<1e-4 for a in A)
        im=[X@g.T for g in G]; H=[k for k in range(len(G)) if same(im[k],X)]; reps=[]
        for k in range(len(G)):
            if not any(same(im[k],im[r]) for r in reps): reps.append(k)
        if len(H)<2: return
        cs=[im[r].mean(0) for r in reps]
        if len(reps)>1 and min(np.linalg.norm(a-b) for i,a in enumerate(cs) for b in cs[:i])<1e-6: return   # 同心必重叠
        key=(len(reps),tuple(np.round(sorted(np.abs(np.array(cs)).sum(0)),4)),tag)
        if key in seen: return
        seen.append(key); out.append(dict(tag=tag,u=u,proj=proj,q0=np.array(q0s),free=free,reps=reps,H=H,size=len(reps)))
    I=np.eye(3)
    for g in G[1:]:
        d=np.linalg.det(g); t=np.trace(g); w,v=np.linalg.eig(g)
        if d>0: u=np.real(v[:,np.argmin(abs(w-1))]); u/=np.linalg.norm(u)
        if d>0 and abs(t+1)<1e-6: add('c2',u,np.outer(u,u),[align([0,0,1],u)],1)
        if d>0 and abs(t)<1e-6: add('c3',u,np.outer(u,u),[align([1,1,1],u),align([1,1,1],-u)],1)
        if d<0 and abs(t-1)<1e-6: u=np.real(v[:,np.argmin(abs(w+1))]); u/=np.linalg.norm(u); add('m',u,I-np.outer(u,u),[align([1,-1,0],u)],1)
    if name=='S4': add('o',[0,0,1],0*I,[np.r_[1.,0,0,0]],1)
    if name in('D2','T'): add('o',[0,0,1],0*I,[np.r_[1.,0,0,0]],0)
    if name=='D2d': add('o',[0,0,1],0*I,[np.r_[math.cos(math.pi/8),0,0,math.sin(math.pi/8)]],0)
    return out
CL={k:classes(k) for k in GR}
def decomps(n,name,maxsp=4):
    """n = |G| m + sum size_c a_c 的所有分解 (a_c 小)"""
    g=len(GR[name]); cl=CL[name]; res=[]
    def rec(i,left,a):
        if i==len(cl):
            if left>=0 and left%g==0: res.append((left//g,tuple(a)))
            return
        mx=1 if cl[i]['tag']=='o' else maxsp-sum(a)
        for k in range(0,mx+1):
            if k*cl[i]['size']<=left: rec(i+1,left-k*cl[i]['size'],a+[k])
    rec(0,n,[]); return res
def energy(C,q,s,G,self_ok,rcut=1.2248):
    B,m,_=C.shape; R=rot(q); U=torch.einsum('bnij,vj->bnvi',R,V0); N=torch.einsum('bnij,vj->bnvi',R,N0); E=torch.einsum('bnij,vj->bnvi',R,E0); h=s/2
    wall=(torch.relu((U+C[:,:,None]).abs()-h[:,None,None,None])**2).sum((1,2,3)); CJ=torch.einsum('gij,bnj->bgni',G,C); d=CJ[:,None]-C[:,:,None,None]
    with torch.no_grad(): b,i,g,j=((d.square().sum(-1)<rcut**2)&self_ok).nonzero(as_tuple=True)
    dd=d[b,i,g,j]; Gg=G[g]; Ui=U[b,i]; Uj=torch.einsum('pij,pvj->pvi',Gg,U[b,j])
    with torch.no_grad():
        Ni=N[b,i]; Nj=torch.einsum('pij,pvj->pvi',Gg,N[b,j]); Ei=E[b,i]; Ej=torch.einsum('pij,pvj->pvi',Gg,E[b,j])
        X=torch.cross(Ei[:,:,None].expand(-1,-1,6,-1),Ej[:,None].expand(-1,6,-1,-1),dim=-1).flatten(1,2); nx=X.norm(dim=-1,keepdim=True); X=torch.where(nx>.05,X/nx.clamp_min(1e-6),Ni[:,:1])
        A=torch.cat([Ni,-Nj,X],1); dA=(A*dd[:,None]).sum(-1,keepdim=True); A=torch.where(dA<0,-A,A); a=torch.einsum('pai,pvi->pav',A,Uj).amin(-1)-torch.einsum('pai,pvi->pav',A,Ui).amax(-1)+dA.abs()[...,0]; ax=A[torch.arange(len(A),device=dev),a.argmax(-1)]
    sep=torch.einsum('pi,pvi->pv',ax,Uj).amin(-1)-torch.einsum('pi,pvi->pv',ax,Ui).amax(-1)+(ax*dd).sum(-1)
    return wall+torch.zeros(B,device=dev).index_add(0,b,torch.where(g==0,1.,.5)*torch.relu(-sep)**2)

def refresh(C,q,G,ok,rcut=1.2248,mg=.08,CH=120000):
    """重建邻居表并为每对选最优轴编号 (44 选 1); 远离接触的对剔除; 分块以省显存"""
    with torch.no_grad():
        R=rot(q); CJ=torch.einsum('gij,bnj->bgni',G,C); d=CJ[:,None]-C[:,:,None,None]; near=((d.square().sum(-1)<rcut**2)&ok).nonzero(); out=[]
        for L in near.split(CH):
            b,i,g,j=L.unbind(1); dd=d[b,i,g,j]; Ri=R[b,i]; Rj=torch.bmm(G[g],R[b,j]); tr=lambda Q,X: torch.einsum('pij,vj->pvi',Q,X); Ui,Uj,Ni,Nj,Ei,Ej=tr(Ri,V0),tr(Rj,V0),tr(Ri,N0),tr(Rj,N0),tr(Ri,E0),tr(Rj,E0)
            X=torch.cross(Ei[:,:,None].expand(-1,-1,6,-1),Ej[:,None].expand(-1,6,-1,-1),dim=-1).flatten(1,2); nx=X.norm(dim=-1,keepdim=True); bad=nx[...,0]<=.05; A=torch.cat([Ni,-Nj,X/nx.clamp_min(1e-6)],1); dA=torch.einsum('pai,pi->pa',A,dd); A=torch.where(dA[...,None]<0,-A,A)
            a=torch.einsum('pai,pvi->pav',A,Uj).amin(-1)-torch.einsum('pai,pvi->pav',A,Ui).amax(-1)+dA.abs(); a[:,8:].masked_fill_(bad,-9.); v,k=a.max(-1); m=v<mg; out.append((b[m],i[m],g[m],j[m],k[m]))
        return tuple(torch.cat(x) for x in zip(*out)) if out else tuple(torch.zeros(0,dtype=torch.long,device=dev) for _ in range(5))
def energy2(C,q,s,G,L):
    b,i,g,j,k=L; B=len(C); R=rot(q); U=torch.einsum('bnij,vj->bnvi',R,V0); wall=(torch.relu((U+C[:,:,None]).abs()-s[:,None,None,None]/2)**2).sum((1,2,3)); Ri=R[b,i]; Rj=torch.bmm(G[g],R[b,j]); dd=torch.einsum('pij,pj->pi',G[g],C[b,j])-C[b,i]
    with torch.no_grad():
        e=(k-8).clamp_min(0); x=torch.cross(torch.einsum('pij,pj->pi',Ri,E0[e//6]),torch.einsum('pij,pj->pi',Rj,E0[e%6]),dim=-1); x=x/x.norm(dim=-1,keepdim=True).clamp_min(1e-6); fi=torch.einsum('pij,pj->pi',Ri,N0[k.clamp_max(3)]); fj=torch.einsum('pij,pj->pi',Rj,N0[(k-4).clamp(0,3)]); ax=torch.where((k<4)[:,None],fi,torch.where((k<8)[:,None],fj,x)); ax=torch.where((ax*dd).sum(-1,keepdim=True)<0,-ax,ax)
    sep=(torch.einsum('pi,pij->pj',ax,Rj)@V0.T).amin(-1)-(torch.einsum('pi,pij->pj',ax,Ri)@V0.T).amax(-1)+(ax*dd).sum(-1)
    return wall+torch.zeros(B,device=dev).index_add(0,b,torch.where(g==0,1.,.5)*torch.relu(-sep)**2)
T32=lambda x: torch.tensor(np.asarray(x),dtype=torch.float32,device=dev)
def run(n,s1,name,m,a,B,IT,seed,keep=24,expand=1.4,init=None,every=5):
    torch.manual_seed(seed); rng=np.random.default_rng(seed); G=T32(GR[name]); k=len(G); sp=[c for c,x in zip(CL[name],a) for _ in range(x)]; S=len(sp); M=m+S; s0=s1*expand
    if init is not None:                          # 局部重启: 现有解加噪声, 随机搬动几块
        C0,q0=init; idx=rng.integers(len(C0),size=B); C=T32(np.stack([C0[i] for i in idx])); q=T32(np.stack([q0[i] for i in idx])); sg=T32(rng.choice([.01,.03,.06,.1],size=B))[:,None,None]; C=C+sg*torch.randn_like(C); q=q+2*sg*torch.randn_like(q)
        for _ in range(3):
            on=torch.rand(B,device=dev)<.6; j=torch.randint(n,(B,),device=dev); r=torch.arange(B,device=dev)[on]; C[r,j[on]]=(torch.rand(len(r),3,device=dev)-.5)*(s1-.5); q[r,j[on]]=torch.randn(len(r),4,device=dev)
        C=C*1.03; s0=s1*1.07
    else: C=(torch.rand(B,m,3,device=dev)-.5)*(s0-.6); q=torch.randn(B,m,4,device=dev)
    C=C.clone().requires_grad_(True); q=(q/q.norm(dim=-1,keepdim=True).clamp_min(1e-6)).clone().requires_grad_(True); pr=[{'params':[C]},{'params':[q]}]
    if S:
        PJ=T32(np.stack([c['proj'] for c in sp])); UU=T32(np.stack([c['u'] for c in sp])); FR=T32([c['free'] for c in sp]); Q0=T32(np.stack([np.stack([c['q0'][rng.integers(len(c['q0']))] for c in sp]) for _ in range(B)]))
        cs=((torch.rand(B,S,3,device=dev)-.5)*(s0-.6)*1.5).requires_grad_(True); th=(torch.rand(B,S,device=dev)*6.2832).requires_grad_(True); pr+=[{'params':[cs]},{'params':[th]}]
    ok=torch.ones(M,k,M,dtype=torch.bool,device=dev); ok[:,0]=torch.triu(torch.ones(M,M,dtype=torch.bool,device=dev),1)
    for t,c in enumerate(sp): ok[m+t,c['H'],m+t]=False
    def full():
        if not S: return C,q
        h=th*FR/2; Q=qm(torch.cat([h.cos()[...,None],h.sin()[...,None]*UU],-1),Q0); return torch.cat([C,torch.einsum('sij,bsj->bsi',PJ,cs)],1),torch.cat([q,Q],1)
    o=torch.optim.Adam(pr,lr=.01,betas=(.9,.99)); T=time.time(); cuts={int(IT*f) for f in (.5,.7,.85)}; PR=[p['params'][0] for p in pr]; mul=[1,2,1,2]; amp=.3 if init is not None else 1.
    for it in range(IT):
        f=it/IT; s=torch.full((B,),s1+(s0-s1)*max(0,1-f/.8)**1.6,device=dev); lr=.012*(1-f)**.8+3e-4
        for g_,u_ in zip(o.param_groups,mul): g_['lr']=lr*u_
        cc,qq=full()
        if it%every==0 or (it-1) in cuts: LL=refresh(cc,qq,G,ok)
        e=energy2(cc,qq,s,G,LL); o.zero_grad(set_to_none=True); e.sum().backward(); o.step()
        with torch.no_grad():
            if m: q/=q.norm(dim=-1,keepdim=True).clamp_min(1e-6)
            if f<.75 and it%4==0:
                for p_,w_ in zip(PR,(.007,.025,.007,.03)): p_+=w_*amp*(1-f/.75)*torch.randn_like(p_)
            if it in cuts:
                kk=e.argsort(); h=B//3
                for p_,w_ in zip(PR,(.024,.06,.024,.06)): p_[kk[-h:]]=p_[kk[:h]]+w_*(1-f)*torch.randn_like(p_[kk[:h]])
    with torch.no_grad():
        CC,Q=full(); e=energy(CC,Q,s,G,ok); sel=[]; last=-1.
        for t in e.argsort().tolist():
            v=e[t].item()
            if v>last*(1+1e-4)+1e-9: sel.append(t); last=v
            if len(sel)>=keep: break
        C1=CC[sel].cpu().numpy().astype(float); R=rot(Q[sel]).cpu().numpy().astype(float); outC=[];outR=[]
        for t in range(M):
            for g in (range(k) if t<m else sp[t-m]['reps']): Gm=GR[name][g]; outC.append(C1[:,t]@Gm.T); outR.append(np.einsum('ij,bjk->bik',Gm,R[:,t])@(Pn if np.linalg.det(Gm)<0 else np.eye(3)))
    assert len(outC)==n,(len(outC),n); return np.stack(outC,1),np.stack(outR,1),e[sel].cpu().numpy(),time.time()-T
if __name__=='__main__':
    if sys.argv[1]=='info':
        for k in CL: print(k,len(GR[k]),[(c['tag'],c['size']) for c in CL[k]])
        print({n:len(decomps(n,'C2')) for n in (23,24,25)})
