# 对所有比公开纪录好至少万分之一的 n: 生成证书 -> 验证器甲 -> 验证器乙 -> 汇总表
import json,os,pickle,subprocess,re,sys
from fractions import Fraction as F
B=json.load(open('tet/baseline.json')); fr={int(k):v for k,v in B['friedman'].items()}; wk={int(k):v for k,v in B['platonic'].items()}
def trunc(x): return '%.5f'%(int(x*1e5+1e-6)/1e5)      # 公开值按截断 5 位取, 对我方更严格
rows=[]; bad=[]
for n in range(13,51):
    rec=trunc(min(fr.get(n,9),wk.get(n,9))); src='Friedman' if fr.get(n,9)<=wk.get(n,9) else 'platonic-packing'; f='tet/best/%d.pkl'%n
    s=pickle.load(open(f,'rb'))[0] if os.path.exists(f) else 9.
    if s>float(rec)*(1-1e-4): rows.append((n,rec,src,s,None)); continue
    c='成果/tetincub_n%d.json'%n; r=subprocess.run(['.venv/bin/python','tet/make_cert.py',str(n)],capture_output=True,text=True)
    a=subprocess.run(['python3','-I','成果/verify_A.py',c,rec],capture_output=True,text=True); b=subprocess.run(['node','成果/verify_B.js',c],capture_output=True,text=True)
    ok=r.returncode==0 and a.returncode==0 and b.returncode==0 and '至少万分之一: True' in a.stdout and '通过: n=%d,'%n in a.stdout and '通过: n=%d,'%n in b.stdout
    if not ok: bad.append(n); print('n=%d 失败'%n,r.stderr[-200:],a.stderr[-200:],b.stderr[-200:]); rows.append((n,rec,src,s,None)); continue
    sa=re.search(r's <= ([\d.]+)',a.stdout)[1]; sb=re.search(r's <= ([\d.]+)',b.stdout)[1]; assert abs(float(sa)-float(sb))<1e-9; rows.append((n,rec,src,s,sa)); print('n=%d 纪录 %s 甲 %s 乙 %s 改进 %.3f%%'%(n,rec,sa,sb,100*(1-float(sa)/float(rec))),flush=True)
with open('成果/汇总表.md','w') as o:
    o.write('| n | 公开纪录 | 出处 | 本项目 | 相对变化 | 状态 |\n|---|---|---|---|---|---|\n')
    for n,rec,src,s,sa in rows: o.write('| %d | %s+ | %s | %s | %s | %s |\n'%(n,rec,src,sa or ('%.5f'%s if s<9 else '未搜'),'%+.3f%%'%(100*(float(sa or s)/float(rec)-1)) if s<9 else '-','破纪录, 双验证通过' if sa else '未破'))
print('破纪录 %d 个'%sum(r[4] is not None for r in rows),'失败',bad)
