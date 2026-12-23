# snap.py save 轮次 : 记下该轮开始时每个 n 的最好 s ; snap.py cmp 轮次 : 与当前比较, 列出改进超过万分之一的 n
import sys,json,pickle,os
D=os.path.dirname(os.path.abspath(__file__)); f=f'{D}/snap_r{sys.argv[2]}.json'
cur={n:float(pickle.load(open(f'{D}/best/{n}.pkl','rb'))[0]) for n in range(13,51)}
if sys.argv[1]=='save' and os.path.exists(f): print('该轮起点已存在, 不覆盖')
elif sys.argv[1]=='save': json.dump(cur,open(f,'w')); print('已记录',len(cur),'个 n')
else:
    old={int(k):v for k,v in json.load(open(f)).items()}
    r=[(n,old[n],cur[n],(old[n]-cur[n])/old[n]) for n in cur]
    big=[x for x in r if x[3]>1e-4]
    print(f'第 {sys.argv[2]} 轮: 改进超过万分之一的有 {len(big)} 个')
    for n,a,b,d in big: print(f'  n={n} {a:.7f} -> {b:.7f}  {d*100:.4f}%')
    print('  其余最大改进 %.2e'%max([x[3] for x in r if x[3]<=1e-4],default=0))
