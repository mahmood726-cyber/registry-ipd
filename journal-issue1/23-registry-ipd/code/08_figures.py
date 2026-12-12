"""Figures 1-4 (300 dpi PNG) from results/*.json. Alt text lives in manuscript.md."""
import json, os, math, statistics
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
H=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(H,'..','results'); F=os.path.join(H,'..','figures')
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':100})
C1,C2,C3='#1b6ca8','#c0562b','#6b6b6b'
# Fig 1 funnel
cen=json.load(open('C:/Projects/registry-ipd/realipd/census_full_aact.json')); rs=json.load(open(os.path.join(R,'registry_summary.json')))
labels=['Trials with posted\nresults','Structured number\nat risk rows','Survival curve, >=3\ntimepoints (strict)','Curve, broad\ndetection','Curve and registry\nHR','Scored, 2-arm\nTier A with HR','Arm roles\ndeterminable']
vals=[cen['universe_trials_with_results'],cen['structured_number_at_risk_rows'],cen['tierA_strict_kaplan_survival_pfs_efs'],cen['tierA_broad_harvester_surv_re'],cen['validation_grade_curve_and_hr_broad'],rs['n_scored'],rs['n_roles_determinable']]
fig,ax=plt.subplots(figsize=(7.2,3.6)); y=range(len(vals))[::-1]
ax.barh(list(y),[max(v,0.5) for v in vals],color=[C3,C3]+[C1]*5); ax.set_xscale('log')
for yi,v,l in zip(y,vals,labels): ax.text(max(v,0.5)*1.15,yi,f'{v:,}',va='center')
ax.set_yticks(list(y)); ax.set_yticklabels(labels); ax.set_xlabel('Number of trials (log scale)'); ax.set_xlim(0.4,3e5)
fig.tight_layout(); fig.savefig(os.path.join(F,'figure1_coverage.png'),dpi=300); plt.close(fig)
# Fig 2 gold
g=json.load(open(os.path.join(R,'gold_variants.json'))); gs=json.load(open(os.path.join(R,'gold_summary.json')))
rows=[r for r in g['rows'] if 'error' not in r and r['n_exp']>=100 and r['n_ctl']>=100]
fig,axs=plt.subplots(1,2,figsize=(7.4,3.6),gridspec_kw={'width_ratios':[1.25,1]})
ax=axs[0]; rr=sorted(rows,key=lambda r:r['variants']['base']['curve_only_logerr'])
for i,r in enumerate(rr):
    v=r['variants']['base']; ax.plot([math.exp(v['curve_only_logerr']),math.exp(v['informed_logerr'])],[i,i],color='#cccccc',lw=1,zorder=1)
    ax.scatter(math.exp(v['curve_only_logerr']),i,color=C2,s=14,zorder=2,label='Curve only' if i==0 else None)
    ax.scatter(math.exp(v['informed_logerr']),i,color=C1,s=14,zorder=2,label='With true event count' if i==0 else None)
ax.axvline(1.2,ls=':',color=C3); ax.set_xscale('log'); ax.set_yticks([]); ax.set_xlabel('Fold error of reconstructed HR (K = 8)'); ax.set_ylabel('29 datasets, 100 or more per arm'); ax.legend(frameon=False,loc='lower right')
ax=axs[1]; Ks=[('K3',3),('K4',4),('K5',5),('K6',6),('base',8),('K12',12)]
for kind,col,lab in (('curve_only',C2,'Curve only'),('informed',C1,'With true event count')):
    ys=[gs['summary']['ge100_per_arm'][k][kind]['median_fold'] for k,_ in Ks]; ax.plot([k for _,k in Ks],ys,'o-',color=col,label=lab)
ax.set_xlabel('Posted timepoints K'); ax.set_ylabel('Median fold error'); ax.legend(frameon=False)
fig.tight_layout(); fig.savefig(os.path.join(F,'figure2_true_ipd.png'),dpi=300); plt.close(fig)
# Fig 3 registry-side
rg=json.load(open(os.path.join(R,'registry_side.json')))['rows']
fig,axs=plt.subplots(1,2,figsize=(7.4,3.6))
ax=axs[0]
det=[r for r in rg if r['determinable']]; und=[r for r in rg if not r['determinable']]
for sub,mk,col,lab in ((det,'o',C1,'Arm roles known (34)'),(und,'x',C3,'Roles not determinable (23)')):
    ax.scatter([math.log(r['registry_HR']) for r in sub],[math.log(r['recon_HR']) for r in sub],marker=mk,color=col,s=22,label=lab)
ax.plot([-1.2,1],[-1.2,1],color='#999999',lw=1); ax.set_xlabel('log registry-posted HR'); ax.set_ylabel('log reconstructed HR'); ax.legend(frameon=False,loc='lower right',fontsize=7)
ax=axs[1]; b=rs['roles_determinable']; names=['Reconstruction','Cumulative-hazard\nratio','Predict HR = 1']; keys=['recon','cumhaz','null']
ks=[b[k]['in_CI'] for k in keys]; ns=[b[k]['n_CI'] for k in keys]; ps=[k/n for k,n in zip(ks,ns)]
lo=[b[k]['in_CI_wilson95'][0] for k in keys]; hi=[b[k]['in_CI_wilson95'][1] for k in keys]
ax.bar(range(3),ps,color=[C1,C3,C3]); ax.errorbar(range(3),ps,yerr=[[p-l for p,l in zip(ps,lo)],[h-p for p,h in zip(ps,hi)]],fmt='none',color='k',capsize=3)
for i,(k,n) in enumerate(zip(ks,ns)): ax.text(i,0.02,f'{k}/{n}',ha='center',color='w' if i==0 else 'k')
ax.set_xticks(range(3)); ax.set_xticklabels(names); ax.set_ylabel('Inside registry 95% CI'); ax.set_ylim(0,1.05)
fig.tight_layout(); fig.savefig(os.path.join(F,'figure3_registry_hr.png'),dpi=300); plt.close(fig)
# Fig 4 simulation
sm=json.load(open(os.path.join(R,'simulation_summary.json')))
fig,axs=plt.subplots(1,2,figsize=(7.4,3.4))
ax=axs[0]; xs=[0.40,0.56,0.74]; 
for m,col,ls,lab in (('K4_co',C2,'--','K = 4, curve only'),('K8_co',C2,'-','K = 8, curve only'),('K4_inf',C1,'--','K = 4, with event count'),('K8_inf',C1,'-','K = 8, with event count')):
    ys=[statistics.mean([sm['A'][f'{s}_drop{d}'][m]['median_fold'] for s in ('PH','nonPH')]) for d in (0,0.02,0.06)]; ax.plot(xs,ys,ls,marker='o',color=col,label=lab)
ax.set_xlabel('Fraction censored (simulated)'); ax.set_ylabel('Median fold error of HR'); ax.legend(frameon=False,fontsize=7)
ax=axs[1]
for j,(k,col) in enumerate((('co',C2),('inf',C1))):
    ws=[statistics.mean([sm['B'][f'{s}_drop{d}'][k]['median_width_fold'] for s in ('PH','nonPH')]) for d in (0,0.02,0.06)]
    ax.bar([i+0.38*j for i in range(3)],ws,width=0.36,color=col,label='Curve only' if k=='co' else 'With event count')
ax.set_xticks([0.19,1.19,2.19]); ax.set_xticklabels(['0.40','0.56','0.74']); ax.set_xlabel('Fraction censored (simulated)'); ax.set_ylabel('Median width of 95% interval (fold)'); ax.legend(frameon=False,title='All 480 intervals covered the true HR',title_fontsize=7,fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(F,'figure4_simulation.png'),dpi=300); plt.close(fig)
print('ok')
