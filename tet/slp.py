import numpy as np, math, sys, time, pickle, json
from numba import njit
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
V0=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/(2*2**.5); N0=-V0/np.linalg.norm(V0,axis=1)[:,None]; E0=np.array([[1,1,0],[1,-1,0],[1,0,1],[1,0,-1],[0,1,1],[0,1,-1]])/2**.5
def rot(q):
    q=q/np.linalg.norm(q,axis=-1,keepdims=True); w,x,y,z=np.moveaxis(q,-1,0)
    return np.stack([1-2*(y*y+z*z),2*(x*y-w*z),2*(x*z+w*y),2*(x*y+w*z),1-2*(x*x+z*z),2*(y*z-w*x),2*(x*z-w*y),2*(y*z+w*x),1-2*(x*x+y*y)],-1).reshape(q.shape[:-1]+(3,3))
@njit(cache=True)
def sat(V,N,E,I,J,C):
    m=len(I); A=np.empty((m,3)); S=np.empty(m)
    for p in range(m):
        i,j=I[p],J[p]; d=C[j]-C[i]; best=-1e9; ba=np.zeros(3)
        for k in range(44):
            if k<4: a=N[i,k].copy()
            elif k<8: a=-N[j,k-4]
            else:
                e=E[i,(k-8)//6]; f=E[j,(k-8)%6]; a=np.array([e[1]*f[2]-e[2]*f[1],e[2]*f[0]-e[0]*f[2],e[0]*f[1]-e[1]*f[0]]); nn=math.sqrt((a*a).sum())
                if nn<1e-6: continue
                a/=nn
                if (a*d).sum()<0: a=-a
            lo=1e9; hi=-1e9
            for v in range(4):
                x=(a*V[j,v]).sum(); y=(a*V[i,v]).sum()
                if x<lo: lo=x
                if y>hi: hi=y
            if lo-hi>best: best=lo-hi; ba=a
        A[p]=ba; S[p]=best
    return A,S
def qexp(w):
    t=np.linalg.norm(w,axis=1); k=np.where(t>1e-12,np.sin(t/2)/np.where(t>1e-12,t,1),.5); return np.c_[np.cos(t/2),w*k[:,None]]
def qmul(a,b): w,x,y,z=a.T; W,X,Y,Z=b.T; return np.stack([w*W-x*X-y*Y-z*Z,w*X+x*W+y*Z-z*Y,w*Y-x*Z+y*W+z*X,w*Z+x*Y-y*X+z*W],1)
def geom(C,q): R=rot(q); return C[:,None]+np.einsum('nij,vj->nvi',R,V0),np.einsum('nij,vj->nvi',R,N0),np.einsum('nij,vj->nvi',R,E0)
def state(C,q,cut=1.45):
    V,N,E=geom(C,q); I,J=np.triu_indices(len(C),1); d=np.linalg.norm(C[I]-C[J],axis=1); k=d<cut; I,J=I[k],J[k]; A,S=sat(V,N,E,I,J,C); return V,I,J,A,S
def merit(C,q,mu): V,I,J,A,S=state(C,q); s=2*np.abs(V).max(); return s+mu*max(0,-S.min()),s,max(0,-S.min())
def polish(C,q,it=80,tr=.05,mu=6.,tol=1e-9,stop=None,tmax=60):
    n=len(C); C=C.copy(); q=q.copy(); M,s,e=merit(C,q,mu); T=time.time(); H=[M]
    for _ in range(it):
        V,I,J,A,S=state(C,q); k=S<4*tr+.02; I,J,A,S=I[k],J[k],A[k],S[k]; m=len(I)
        ref=np.where(np.abs(A[:,:1])<.7,1,0)*np.array([[1.,0,0]])+np.where(np.abs(A[:,:1])<.7,0,1)*np.array([[0,1.,0]]); t1=np.cross(A,ref); t1/=np.linalg.norm(t1,axis=1)[:,None]; t2=np.cross(A,t1); mid=(C[I]+C[J])/2
        aj=np.einsum('pi,pvi->pv',A,V[J]-mid[:,None]); ai=np.einsum('pi,pvi->pv',A,V[I]-mid[:,None]); b=(aj.min(1)+ai.max(1))/2
        # 变量: dc(3n) dw(3n) s e  | da1 da2 db (m)
        o1,o2=6*n+2,6*n+2; nv=6*n+2+3*m; ro=[];co=[];va=[]; rh=[]; r0=0; P=np.arange(m)
        def add(r,c,v): ro.append(np.broadcast_to(r,v.shape).ravel()); co.append(np.broadcast_to(c,v.shape).ravel()); va.append(v.ravel())
        for sg,B,vv in ((-1,J,aj),(1,I,ai)):       # j: -(a.v-b)<=e ; i: (a.u-b)<=e
            X=V[B]-C[B][:,None]; W=V[B]-mid[:,None]; r=(r0+4*P[:,None]+np.arange(4))
            for d in range(3): add(r,(3*B+d)[:,None],sg*np.repeat(A[:,d:d+1],4,1))
            cr=np.cross(X,A[:,None]);                # a.(w x r)=w.(r x a)
            for d in range(3): add(r,(3*n+3*B+d)[:,None],sg*cr[...,d])
            add(r,(6*n+2+3*P)[:,None],sg*np.einsum('pi,pvi->pv',t1,W)); add(r,(6*n+3+3*P)[:,None],sg*np.einsum('pi,pvi->pv',t2,W)); add(r,(6*n+4+3*P)[:,None],-sg*np.ones((m,4))); add(r,6*n+1,-.5*np.ones((m,4)))
            rh.append((-sg*(vv-b[:,None])).ravel()); r0+=4*m
        # 墙
        for d in range(3):
            for sg in (1,-1):
                i,v=np.where(sg*V[:,:,d]>s/2-4*tr-.02); k=len(i); r=r0+np.arange(k); X=V[i,v]-C[i]; add(r,3*i+d,sg*np.ones(k)); a=np.zeros(3); a[d]=sg; cr=np.cross(X,a)
                for g in range(3): add(r,3*n+3*i+g,cr[:,g])
                add(r,6*n,-.5*np.ones(k)); rh.append(-sg*V[i,v,d]); r0+=k
        Aub=coo_matrix((np.concatenate(va),(np.concatenate(ro),np.concatenate(co))),shape=(r0,nv)).tocsr(); c=np.zeros(nv); c[6*n]=1; c[6*n+1]=mu
        lb=np.r_[np.full(3*n,-tr),np.full(3*n,-2*tr),0,0,np.full(3*m,-4*tr)]; ub=np.r_[np.full(3*n,tr),np.full(3*n,2*tr),99,9,np.full(3*m,4*tr)]
        R=linprog(c,A_ub=Aub,b_ub=np.concatenate(rh),bounds=np.c_[lb,ub],method='highs',options=dict(time_limit=20.))
        if R.x is None or R.fun is None:
            tr*=.3
            if time.time()-T>tmax: break
            continue
        x=R.x; C2=C+x[:3*n].reshape(n,3); q2=qmul(qexp(x[3*n:6*n].reshape(n,3)),q); q2/=np.linalg.norm(q2,axis=1)[:,None]; M2,s2,e2=merit(C2,q2,mu)
        if M2<M-1e-13: g=(M-M2)/max(M-R.fun,1e-18); tr=min(.12,tr*1.7) if g>.6 else (tr if g>.25 else tr*.5); C,q,M,s,e=C2,q2,M2,s2,e2
        else: tr*=.3
        H.append(M)
        if tr<tol or (len(H)>8 and H[-8]-M<1e-9) or time.time()-T>tmax: break
        if stop and len(H)>10 and M>stop+.6*(H[-6]-M): break
    return C,q,s,e,M
def work(a):
    C,q,stop=a
    try: C,q,s,e,M=polish(C,q,stop=stop); return M+0.,s,e,C,q
    except Exception as ex: return 99.,99.,99.,C,q
if __name__=='__main__':
    from multiprocessing import Pool
    B0=json.load(open('tet/baseline.json'))['best']; r=pickle.load(open('tet/test.pkl','rb')); n=r[0].shape[1]; t=time.time(); work((r[0][0],r[1][0],None)); print('one %.1fs'%(time.time()-t)); t=time.time()
    with Pool(24) as p: R=p.map(work,[(c,q,None) for c,q in zip(r[0][:48],r[1][:48])],chunksize=1)
    R.sort(key=lambda a:a[0]); print(n,'基准',B0[str(n)],[ '%.6f/%.0e'%(a[1],a[2]) for a in R[:8]],'%.0fs'%(time.time()-t))
