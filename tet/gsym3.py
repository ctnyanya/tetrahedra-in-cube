import torch, math, sys, time, pickle, json, os, numpy as np
from gpu3 import V0,N0,E0,rot,dev
torch.backends.cuda.matmul.allow_tf32=True
def M(*r): return np.array(r,float)
c2z=M([-1,0,0],[0,-1,0],[0,0,1]); c2x=M([1,0,0],[0,-1,0],[0,0,-1]); c4=M([0,-1,0],[1,0,0],[0,0,1]); c3=M([0,0,1],[1,0,0],[0,1,0]); inv=-np.eye(3); mz=np.diag([1,1,-1.]); md=M([0,1,0],[1,0,0],[0,0,1]); c2d=M([0,1,0],[1,0,0],[0,0,-1]); s4=c4@mz; mx=np.diag([-1.,1,1])
def gen(*g):
    G=[np.eye(3)]; ch=True
    while ch:
        ch=False
        for a in list(G):
            for b in g:
                c=a@b
                if not any(np.allclose(c,d) for d in G): G.append(c); ch=True
    return np.array(G)
GR={'C1':gen(),'C2':gen(c2z),'C2d':gen(c2d),'Ci':gen(inv),'Cs':gen(mz),'Csd':gen(md),'C3':gen(c3),'C4':gen(c4),'S4':gen(s4),'D2':gen(c2z,c2x),'D2d':gen(c2z,c2d),'C2v':gen(c2z,mx),'C2vd':gen(c2z,md),'C2h':gen(c2z,inv),'C3i':gen(c3,inv),'D3':gen(c3,-md),'C3v':gen(c3,md),'D2h':gen(c2z,c2x,inv),'D4':gen(c4,c2x),'T':gen(c3,c2z)}
P=torch.tensor([[0,1.,0],[1,0,0],[0,0,1]],device=dev)
# C3 类: 允许轴上的块 (nax)
def energy(C,q,s,G,g0,rcut=1.2248):
    B,m,_=C.shape; R=rot(q); U=torch.einsum('bnij,vj->bnvi',R,V0); N=torch.einsum('bnij,vj->bnvi',R,N0); E=torch.einsum('bnij,vj->bnvi',R,E0); h=s/2
    wall=0; V=U+C[:,:,None]; wall=(torch.relu(V.abs()-h[:,None,None,None])**2).sum((1,2,3))      # 群保持立方体, 只算代表元
    CJ=torch.einsum('gij,bnj->bgni',G,C); d=CJ[:,None]-C[:,:,None,None]                                      # [B,m,g,m,3]
    with torch.no_grad():
        near=(d.square().sum(-1)<rcut**2); near[:,torch.arange(m),0,torch.arange(m)]=False
        tri=torch.triu(torch.ones(m,m,device=dev,dtype=torch.bool),1); near[:,:,0]&=tri                    # g=e 只取 i<j
        b,i,g,j=near.nonzero(as_tuple=True)
    dd=d[b,i,g,j]; Gg=G[g]; Ui=U[b,i]; Uj=torch.einsum('pij,pvj->pvi',Gg,U[b,j])
    with torch.no_grad():
        Ni=N[b,i]; Nj=torch.einsum('pij,pvj->pvi',Gg,N[b,j]); Ei=E[b,i]; Ej=torch.einsum('pij,pvj->pvi',Gg,E[b,j])
        X=torch.cross(Ei[:,:,None].expand(-1,-1,6,-1),Ej[:,None].expand(-1,6,-1,-1),dim=-1).flatten(1,2); nx=X.norm(dim=-1,keepdim=True); X=torch.where(nx>.05,X/nx.clamp_min(1e-6),Ni[:,:1])
        A=torch.cat([Ni,-Nj,X],1); dA=(A*dd[:,None]).sum(-1,keepdim=True); A=torch.where(dA<0,-A,A); a=torch.einsum('pai,pvi->pav',A,Uj).amin(-1)-torch.einsum('pai,pvi->pav',A,Ui).amax(-1)+dA.abs()[...,0]; ax=A[torch.arange(len(A),device=dev),a.argmax(-1)]
    sep=torch.einsum('pi,pvi->pv',ax,Uj).amin(-1)-torch.einsum('pi,pvi->pv',ax,Ui).amax(-1)+(ax*dd).sum(-1)
    w=torch.where(g==0,1.,.5); return wall+torch.zeros(B,device=dev).index_add(0,b,w*torch.relu(-sep)**2)
def run(n,s1,name,B,IT,seed,keep=48,expand=1.4):
    G=torch.tensor(GR[name],device=dev,dtype=torch.float32); k=len(G); 
    if n%k: return None
    m=n//k; torch.manual_seed(seed); s0=s1*expand; C=((torch.rand(B,m,3,device=dev)-.5)*(s0-.6)).requires_grad_(True); q=torch.randn(B,m,4,device=dev); q=(q/q.norm(dim=-1,keepdim=True)).requires_grad_(True)
    o=torch.optim.Adam([{'params':[C],'lr':.01},{'params':[q],'lr':.02}],betas=(.9,.99)); T=time.time(); cuts={int(IT*f) for f in (.5,.7,.85)}
    for it in range(IT):
        f=it/IT; s=torch.full((B,),s1+(s0-s1)*max(0,1-f/.8)**1.6,device=dev); lr=.012*(1-f)**.8+3e-4; o.param_groups[0]['lr']=lr; o.param_groups[1]['lr']=2*lr
        e=energy(C,q,s,G,0); o.zero_grad(set_to_none=True); e.sum().backward(); o.step()
        with torch.no_grad():
            q/=q.norm(dim=-1,keepdim=True)
            if f<.75 and it%4==0: a=(1-f/.75); C+=.007*a*torch.randn_like(C); q+=.025*a*torch.randn_like(q)
            if it in cuts:
                kk=e.argsort(); h=B//3; C[kk[-h:]]=C[kk[:h]]+.012*(1-f)*2*torch.randn_like(C[kk[:h]]); q[kk[-h:]]=q[kk[:h]]+.03*(1-f)*2*torch.randn_like(q[kk[:h]])
    with torch.no_grad():
        e=energy(C,q,s,G,0); kk=e.argsort(); 
        # 去重: 能量过近的只留一个
        sel=[]; last=-1.
        for t in kk.tolist():
            v=e[t].item()
            if v>last*(1+1e-4)+1e-9: sel.append(t); last=v
            if len(sel)>=keep: break
        C,q=C[sel],q[sel]; R=rot(q); CJ=torch.einsum('gij,bnj->bgni',G,C).flatten(1,2); det=torch.linalg.det(G); RR=torch.stack([torch.einsum('ij,bnjk->bnik',G[g],R)@(P if det[g]<0 else torch.eye(3,device=dev)) for g in range(k)],1).flatten(1,2)
    return CJ.cpu().numpy().astype(float),RR.cpu().numpy().astype(float),e[sel].cpu().numpy(),time.time()-T
if __name__=='__main__':
    # argv: 任务文件(json 列表 [n,s1,name,B,IT,seed,keep]) 前缀
    for t,job in enumerate(json.load(open(sys.argv[1]))):
        r=run(*job); f='%s_%d'%(sys.argv[2],t); pickle.dump(r,open(f+'.tmp','wb')); os.replace(f+'.tmp',f+'.pkl')
