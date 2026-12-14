"""post-pass: add the actual current-picker numbers (genotyping.PeakPicker on each sub-peak) as cluster keys"""
import pickle,numpy as np
from common import trace
from methods import a_sum
rows=pickle.load(open('results.pkl','rb'))
st=dict(n=0,on_fallback=0,end_fallback=0)
for r in rows:
    if 'fail' in r or not r.get('cur') or None in r['cur']: continue
    c1,c2=r['cur']; y=trace(r['run'],r['well'])
    r['res'][('P0','CUR','A0')]=c1['area']+c2['area']
    s,e=c1['onset'],c2['end']
    r['res'][('P0','CURd2','A0')]=a_sum(y,s,e,True)
    r['bnd'][('P0','CURd2')]=(s,e); r['bnd'][('P0','CUR')]=(c1['left'],c2['right'])
    for c in (c1,c2):
        st['n']+=1; st['on_fallback']+=c['onset']==c['left']; st['end_fallback']+=c['end']==c['right']
pickle.dump(rows,open('results.pkl','wb')); print(st)
