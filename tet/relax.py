# 从 best[n+1] 去掉一块 或 对 best[n] 自身扰动, 粗修后按得分取前几名深修. 用法 relax.py "23,22,47" 每个n秒数 seed 进程数
import sys,time,json,pickle,os; sys.path.insert(0,"tet"); from sweep import *; from slp import *
def job(a):
    C,q,sd,lv,own=a; g=np.random.default_rng(sd); n=len(C)
    if lv: C=C+g.normal(0,[0,.01,.03,.06][lv],C.shape); q=q+g.normal(0,[0,.02,.06,.12][lv],q.shape); q/=np.linalg.norm(q,axis=1)[:,None]
    if lv==3 or (own and lv==2):                                                  # 随机转一块或两块
        for i in g.choice(n,g.integers(1,3),replace=False): x=g.normal(size=4); q[i]=x/np.linalg.norm(x)
    try: C,q,s,e,M=polish(C,q,it=12); return M,C,q,own
    except Exception: return 99.,C,q,own
if __name__=='__main__':
    B0=json.load(open('tet/baseline.json'))['best']; TM=float(sys.argv[2]); S=int(sys.argv[3]); sd=S*10**6; P=int(sys.argv[4]) if len(sys.argv)>4 else 8; rg=np.random.default_rng(S)
    with SafePool(P) as p:
        for n in map(int,sys.argv[1].split(',')):
            T=time.time(); k=0; b=load(n); best=b[0] if b else 9.; t=0
            while time.time()-T<TM:
                c=load(n+1); b=load(n); J=[]
                if c: J+=[(np.delete(c[1],i,0),np.delete(c[2],i,0),sd+1000*n+k*100+j,0 if t==0 and S%100==1 else int(rg.integers(0,4)),False) for j,i in enumerate(rg.permutation(n+1)[:32])]
                if b: J+=[(b[1],b[2],sd+1000*n+k*100+50+j,int(rg.integers(1,4)),True) for j in range(24)]
                k+=1; t+=len(J); A=sorted(p.map(job,J,chunksize=1),key=lambda a:a[0]); U=[]
                for a in A:
                    if a[3] and b and np.linalg.norm(a[1]-b[1],axis=1).max()<.02: continue      # 滑回原解
                    if all(abs(a[0]-u[0])>1e-6 for u in U): U.append(a)
                R=[a for a in p.map(fine,[(a[1],a[2],0) for a in U[:2*P]],chunksize=1) if a[2]<1e-7]
                if R:
                    r=min(R,key=lambda a:a[1])
                    if r[1]<best-1e-9: best=r[1]; save(n,r,'relax')
            print('n=%d relax %.6f 本批最好 %.6f 基准 %.5f 相对 %+.3f%% 试 %d 次 %.0fs'%(n,best,min([a[1] for a in R],default=9),B0[str(n)],100*(best/B0[str(n)]-1),t,time.time()-T),flush=True)
