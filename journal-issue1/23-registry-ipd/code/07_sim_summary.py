"""Summarise results/simulation.json -> results/simulation_summary.json (by dropout level and scenario)."""
import json, os, math, statistics
H=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(H,'..','results')
d=json.load(open(os.path.join(R,'simulation.json')))
def agg(cells, key):
    errs=[]
    for c in cells:
        for r in c['rows']:
            if r.get(key) is not None: errs.append(r[key])
    f=[math.exp(abs(e)) for e in errs]
    return {'n':len(errs),'median_log_bias':round(statistics.median(errs),4),'median_fold':round(statistics.median(f),3),'within20':round(sum(1 for v in f if v<1.2)/len(f),3),'p90_fold':round(sorted(f)[int(.9*(len(f)-1))],3)}
def cov(cells,key):
    k=n=0; w=[]
    for c in cells:
        for r in c['rows']:
            x=r.get(key)
            if x: n+=1; k+=x['covered']; w.append(x['hi']/x['lo'])
    return {'covered':k,'n':n,'coverage':round(k/n,3),'median_width_fold':round(statistics.median(w),3)}
out={'A':{},'B':{},'cens_realised':{}}
for scen in ('PH','nonPH'):
    for drop in (0,0.02,0.06):
        cs=[c for c in d['A'] if c['cell']['scen']==scen and c['cell']['drop']==drop]
        k=f'{scen}_drop{drop}'
        out['cens_realised'][k]=round(statistics.mean(r['cens'] for c in cs for r in c['rows']),3)
        out['A'][k]={m:agg(cs,m) for m in ('K4_co','K4_inf','K8_co','K8_inf')}
        cb=[c for c in d['B'] if c['cell']['scen']==scen and c['cell']['drop']==drop]
        out['B'][k]={'co':cov(cb,'co'),'inf':cov(cb,'inf')}
out['B_all']={'co':cov(d['B'],'co'),'inf':cov(d['B'],'inf')}
out['A_all']={m:agg(d['A'],m) for m in ('K4_co','K4_inf','K8_co','K8_inf')}
json.dump(out,open(os.path.join(R,'simulation_summary.json'),'w'),indent=1)
for k,v in out['A'].items(): print(k,out['cens_realised'][k],{m:(x['median_log_bias'],x['median_fold'],x['within20']) for m,x in v.items()})
for k,v in out['B'].items(): print(k,v)
print(out['B_all'])
