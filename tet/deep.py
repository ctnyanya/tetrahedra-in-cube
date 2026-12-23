# 深度精修: 对现有最好解反复换信赖域重启, 直到不再下降, 写回 best. 用法 deep.py "n列表" 进程数
import sys,time; sys.path.insert(0,'tet'); from sweep import *; from slp import *
def deepen(C,q,tmax=150,trs=(.05,.01,.002,3e-4)):
    T=time.time(); b=None
    while time.time()-T<tmax:
        s0=b[1] if b else 9.
        for tr in trs:
            C2,q2,s,e,M=polish(C,q,it=150,tr=tr,tol=1e-11,tmax=max(5,tmax-(time.time()-T)))
            if e<1e-7 and (b is None or s<b[1]): b=(s,s,e,C2,q2); C,q=C2,q2
        if b is None or s0-b[1]<1e-8: break
    return b
def J1(a):
    n,k=a; s,C,q,src=load(n); r=deepen(C,q,trs=((.05,.01,.002,3e-4),(.002,3e-4,3e-5),(.12,.03,.005))[k]); return n,s,r,src
if __name__=='__main__':
    L=[int(x) for x in sys.argv[1].split(',')]
    with Pool(int(sys.argv[2])) as p:
        for n,s,r,src in p.imap_unordered(J1,[(n,k) for n in L for k in range(3)]):
            if r and r[1]<s-1e-9:
                old=save(n,r,src)
                if s-r[1]>1e-6: print('n=%d %.7f -> %.7f  %.4f%%'%(n,s,r[1],(1-r[1]/s)*100),flush=True)
