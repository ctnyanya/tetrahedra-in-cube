# 给现有最好解加微小扰动后深度精修(打破对称鞍点), 写回库
import sys; sys.path.insert(0,'tet'); from sweep import *
def K(a):
    n,sd=a; s,C,q,src=load(n); g=np.random.default_rng(sd); z=[1e-4,1e-3,3e-3][sd%3]; C=C+g.normal(0,z,C.shape); q=q+g.normal(0,2*z,q.shape); q/=np.linalg.norm(q,axis=1)[:,None]
    try: return n,s,deepen(C,q,tmax=120,trs=(.02,.005,.001,1e-4)),src
    except Exception: return n,s,None,src
if __name__=='__main__':
    with Pool(8) as p:
        for n,s,r,src in p.imap_unordered(K,[(n,sd) for n in map(int,sys.argv[1].split(',')) for sd in range(6)]):
            if r and r[1]<s-1e-7 and r[2]<1e-7 and save(n,r,src) and s-r[1]>1e-6: print('n=%d %.7f -> %.7f  %.4f%% (%s)'%(n,s,r[1],(1-r[1]/s)*100,src),flush=True)
