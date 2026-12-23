# 全范围搜索一轮. 用法 sweep.py 轮次 [起 止] ; GPU 子进程产候选, CPU 池精修
import sys,json,time,os,pickle,subprocess,fcntl; sys.path.insert(0,'tet'); import numpy as np
from multiprocessing import Pool
if len(sys.argv)<=4 or not sys.argv[0].endswith('sweep.py'):
    from slp import *; from scipy.spatial.transform import Rotation as Ro
GPY=os.environ.get('TORCH_PYTHON','python3'); B0={int(k):v for k,v in json.load(open('tet/baseline.json'))['best'].items()}
def load(n):
    f='tet/best/%d.pkl'%n
    return pickle.load(open(f,'rb')) if os.path.exists(f) else None
def save(n,R,src):                                 # 加锁, 仅在更优时覆盖
    with open('tet/lock','w') as L:
        fcntl.flock(L,fcntl.LOCK_EX); old=load(n)
        if old is None or R[1]<old[0]-1e-9: pickle.dump((R[1],R[3],R[4],src),open('tet/best/%d.tmp'%n,'wb')); os.replace('tet/best/%d.tmp'%n,'tet/best/%d.pkl'%n); return old[0] if old else 9.
def R2q(R): x=Ro.from_matrix(R).as_quat(); return np.c_[x[:,3],x[:,:3]]
class SafePool:                                    # 有任务超时(求解器死循环)就丢弃它并重建进程池
    def __init__(self,n): self.n=n; self.p=Pool(n)
    def __enter__(self): return self
    def __exit__(self,*a): self.close()
    def close(self):                               # 先正常终止, 10 秒不成再强杀; 放线程里以防死锁
        import threading; ws=list(self.p._pool); t=threading.Thread(target=self.p.terminate,daemon=True); t.start(); t.join(10)
        for w in ws: w.kill()
    def map(self,f,J,chunksize=1,limit=300):
        J=list(J); A=[self.p.apply_async(f,(j,)) for j in J]; T=time.time(); out=[]; bad=0
        for a in A:
            try: out.append(a.get(max(.05,limit-(time.time()-T))))
            except Exception: bad+=1
        if bad:
            print('丢弃 %d/%d 个超时或出错的任务, 重建进程池'%(bad,len(J)),flush=True)
            self.close(); self.p=Pool(self.n)
        return out
def deepen(C,q,tmax=40,trs=(.05,.01,.002,3e-4)):     # 反复换信赖域重启直到不再下降
    T=time.time(); b=None
    while time.time()-T<tmax:
        s0=b[1] if b else 9.
        for tr in trs:
            C2,q2,s,e,M=polish(C,q,it=150,tr=tr,tol=1e-11,tmax=max(3,tmax-(time.time()-T)))
            if e<1e-7 and (b is None or s<b[1]): b=(s,s,e,C2,q2)
            C,q=C2,q2
            if time.time()-T>tmax: break
        if b is None or s0-b[1]<1e-8: break
    return b or (99.,99.,99.,C,q)
def coarse(a):
    try: C,q,s,e,M=polish(a[0],a[1],it=12); return M,C,q
    except Exception: return 99.,a[0],a[1]
def fine(a):                                       # sd>0: 加微小扰动打破对称鞍点
    C,q,sd=a
    if sd: g=np.random.default_rng(sd); C=C+g.normal(0,2e-3,C.shape); q=q+g.normal(0,4e-3,q.shape); q/=np.linalg.norm(q,axis=1)[:,None]
    try: return deepen(C,q)
    except Exception: return 99.,99.,99.,C,q
def refine(p,cq,sym,sd):                           # 粗修全部, 按得分取前几名深修
    A=sorted(p.map(coarse,cq,chunksize=1),key=lambda a:a[0]); U=[]
    for a in A:
        if all(abs(a[0]-u[0])>1e-7 for u in U): U.append(a)
    J=[(a[1],a[2],0) for a in U[:5]]+[(a[1],a[2],sd+i) for i,a in enumerate(U[:5],1)] if sym else [(a[1],a[2],0) for a in U[:10]]
    return p.map(fine,J,chunksize=1)
def producer(rd,lo,hi,pre):
    from eng import run,decomps,torch
    torch.cuda.set_per_process_memory_fraction(.38)
    main=['C2','C2d','Ci','C3','S4','D2','D2d','C4','D3','C3i']; ext=['Cs','Csd','C2v','C2vd','C2h','C3v','D2h','D4']; k=0
    for n in range(lo,hi+1):
        rng=np.random.default_rng(rd*1000+n); b=load(n); s1=min(B0[n],b[0] if b else 9)*.99; J=[('C1',(n,()))]
        ok=[g for g in main if any(d[0]>0 for d in decomps(n,g))]; must=[g for g in ok if g in('C2','C3','Ci','S4','C3i')]; rest=[g for g in ok if g not in must]
        for g in must+[g for g in must if g in('S4','C3','C3i')]+list(rng.permutation(rest)[:2]):
            D=[d for d in decomps(n,g) if d[0]>0]
            if D: w=np.exp(-1.5*np.array([sum(d[1]) for d in D])); J.append((g,D[rng.choice(len(D),p=w/w.sum())]))
        J+=[('L',(n,()))]*2
        for g,(m,a) in J:
            while os.path.exists('%s_%d.pkl'%(pre,k-4)): time.sleep(.3)     # 别超前太多
            init=None
            if g=='L':
                src=[]; b=load(n); c=load(n+1); s1=min(B0[n],b[0] if b else 9)*.992
                if b: src+=[(b[1],b[2])]*6
                if c: src+=[(np.delete(c[1],i,0),np.delete(c[2],i,0)) for i in rng.permutation(n+1)[:6]]
                if not src: continue
                init=([x[0] for x in src],[x[1] for x in src])
            B=int(min(3072,max(768,36000//m))); sd=int(rng.integers(2**31)); r=None
            while r is None:
                try: r=run(n,s1,'C1' if g=='L' else g,m,a,B,1400,sd,40,init=init)
                except torch.cuda.OutOfMemoryError: B//=2
                torch.cuda.empty_cache(); pickle.dump((n,g,(m,a))+r,open(pre+'.t','wb')); os.replace(pre+'.t','%s_%d.pkl'%(pre,k)); k+=1
    open(pre+'.done','w').write(str(k))
if __name__=='__main__':
    rd=int(sys.argv[1]); lo,hi=(int(sys.argv[2]),int(sys.argv[3])) if len(sys.argv)>3 else (13,50); pre='tet/tmp_r%d_%d'%(rd,lo)
    if len(sys.argv)>4: producer(rd,lo,hi,pre); sys.exit()
    for f in os.listdir('tet'):
        if f.startswith(os.path.basename(pre)+'_') or f==os.path.basename(pre)+'.done': os.remove('tet/'+f)
    g=subprocess.Popen([GPY,'tet/sweep.py',str(rd),str(lo),str(hi),'gpu']); k=0; T=time.time(); cur=None; log=open('tet/sweep_log.jsonl','a'); st={}
    def flush():
        if cur is None: return
        b=load(cur); s=b[0] if b else 9.; print('[%d] n=%d 本轮最好 %.5f(%s) 历史最好 %.5f(%s) 公开 %.5f 相对 %+.3f%% %s | %.0fs'%(rd,cur,*min(st.values()),s,b[3] if b else '-',B0[cur],100*(s/B0[cur]-1),'<<<' if s<B0[cur]*(1-1e-4) else '',time.time()-T),flush=True)
    with SafePool(10) as p:
        while True:
            f='%s_%d.pkl'%(pre,k)
            if not os.path.exists(f):
                if os.path.exists(pre+'.done') and int(open(pre+'.done').read())==k: break
                if g.poll() not in (None,0): print('GPU 进程退出',g.poll(),flush=True); break
                time.sleep(.3); continue
            r=pickle.load(open(f,'rb')); n,name,dec=r[:3]
            if n!=cur: flush(); cur=n; st={}
            R=refine(p,[(c,R2q(q)) for c,q in zip(r[3],r[4])],name not in('C1','L'),rd*10**6+k*100); os.remove(f); k+=1
            R=[a for a in R if a[2]<1e-7]; s=min((a[1] for a in R),default=9.); st[(name,k)]=(s,name); old=save(n,min(R,key=lambda a:a[1]),'r%d-%s%s'%(rd,name,list(dec[1]) if any(dec[1]) else '')) if R else None
            log.write(json.dumps(dict(rd=rd,n=n,g=name,m=int(dec[0]),a=[int(x) for x in dec[1]],s=round(s,7),old=old and round(old,7)))+'\n'); log.flush(); open(pre+'.alive','w').close()
        flush()
    for x in('.done','.alive'):
        if os.path.exists(pre+x): os.remove(pre+x)
    print('第 %d 轮结束 %.0fs, 任务 %d'%(rd,time.time()-T,k),flush=True)
