"""Figures 1-4 (300 dpi PNG) from results/*.json. Alt text lives in manuscript.md."""
import json, os, math, statistics
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker
H=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(H,'..','results'); F=os.path.join(H,'..','figures')
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':100})
C1,C2,C3='#1b6ca8','#c0562b','#6b6b6b'
# Fig 1: record flow (live records, 12 December 2026)
ev=json.load(open(os.path.join(R,'event_count_screen.json'))); ls=json.load(open(os.path.join(R,'live_summary.json'))); lk=json.load(open(os.path.join(R,'live_link_summary.json')))
labels=['Harvested records','Curve reproduced from a live\noutcome measure','... and two-arm','... and hazard ratio for the\nsame endpoint','... and reference arm resolved\n(scored)','... with a two-sided 95% interval']
vals=[ev['records'],ev['matched_outcome'],ev['two_arm_matched'],lk['with_hr'],lk['hr_resolved'],ls['n_with_95ci']]
fig,ax=plt.subplots(figsize=(7.2,3.2)); y=list(range(len(vals))[::-1])
ax.barh(y,vals,color=C1)
for yi,v in zip(y,vals): ax.text(v+6,yi,f'{v:,}',va='center')
ax.set_yticks(y); ax.set_yticklabels(labels); ax.set_xlabel('Records'); ax.set_xlim(0,660)
fig.tight_layout(); fig.savefig(os.path.join(F,'figure1_flow.png'),dpi=300); plt.close(fig)
# Fig 3 gold
g=json.load(open(os.path.join(R,'gold_variants.json'))); gs=json.load(open(os.path.join(R,'gold_summary.json')))
rows=[r for r in g['rows'] if 'error' not in r and r['ds'] not in gs['duplicate_removed'] and r['n_exp']>=100 and r['n_ctl']>=100]
fig,axs=plt.subplots(1,2,figsize=(7.4,3.6),gridspec_kw={'width_ratios':[1.25,1]})
ax=axs[0]; rr=sorted(rows,key=lambda r:r['variants']['base']['curve_only_logerr'])
for i,r in enumerate(rr):
    v=r['variants']['base']; ax.plot([math.exp(v['curve_only_logerr']),math.exp(v['informed_logerr'])],[i,i],color='#cccccc',lw=1,zorder=1)
    ax.scatter(math.exp(v['curve_only_logerr']),i,color=C2,s=14,zorder=2,label='Curve only' if i==0 else None)
    ax.scatter(math.exp(v['informed_logerr']),i,color=C1,s=14,zorder=2,label='With true event count' if i==0 else None)
ax.axvline(1.2,ls=':',color=C3); ax.set_xscale('log'); ticks=[1,1.2,1.5,1.8,2.5]; hi_=max(math.exp(r['variants']['base']['curve_only_logerr']) for r in rows); ax.set_xticks([t for t in ticks if t<=hi_*1.05]); ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v,_: f'{v:g}')); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_yticks([]); ax.set_xlabel('Fold error of reconstructed HR (K = 8)'); ax.set_ylabel(f'{len(rows)} datasets, 100 or more per arm'); ax.legend(frameon=False,loc='lower right')
ax=axs[1]; Ks=[('K3',3),('K4',4),('K5',5),('K6',6),('base',8),('K12',12)]
for kind,col,lab in (('curve_only',C2,'Curve only'),('informed',C1,'With true event count')):
    ys=[gs['summary']['ge100_per_arm'][k][kind]['median_fold'] for k,_ in Ks]; ax.plot([k for _,k in Ks],ys,'o-',color=col,label=lab)
ax.set_xlabel('Posted timepoints K'); ax.set_ylabel('Median fold error'); ax.legend(frameon=False)
fig.tight_layout(); fig.savefig(os.path.join(F,'figure3_true_ipd.png'),dpi=300); plt.close(fig)
# Fig 2 real records, same-outcome hazard ratios
rg=json.load(open(os.path.join(R,'live_scores.json')))
fig,axs=plt.subplots(1,2,figsize=(7.4,3.6))
ax=axs[0]
ax.scatter([math.log(r['registry_HR']) for r in rg],[math.log(r['recon_HR']) for r in rg],color=C1,s=24)
lo=min(min(math.log(r['registry_HR']),math.log(r['recon_HR'])) for r in rg)-0.1; hi=max(max(math.log(r['registry_HR']),math.log(r['recon_HR'])) for r in rg)+0.1
ax.plot([lo,hi],[lo,hi],color='#999999',lw=1); ax.set_xlabel('log registry-posted HR'); ax.set_ylabel('log reconstructed HR (curve only)')
ax=axs[1]; names=['Recon-\nstruction','Cumulative-\nhazard ratio','HR = 1']; keys=['recon','cumhaz','null']
ks=[ls[k]['in_CI'] for k in keys]; ns=[ls[k]['n_CI'] for k in keys]; ps=[k/n for k,n in zip(ks,ns)]
low=[ls[k]['wilson95'][0] for k in keys]; up=[ls[k]['wilson95'][1] for k in keys]
ax.bar(range(3),ps,color=[C1,C3,C3]); ax.errorbar(range(3),ps,yerr=[[p-l for p,l in zip(ps,low)],[h-p for p,h in zip(ps,up)]],fmt='none',color='k',capsize=3)
for i,(k,n) in enumerate(zip(ks,ns)): ax.text(i,0.02,f'{k}/{n}',ha='center',color='w' if i==0 else 'k')
ax.set_xticks(range(3)); ax.set_xticklabels(names,fontsize=8); ax.set_ylabel('Inside registry 95% CI'); ax.set_ylim(0,1.05)
fig.tight_layout(); fig.savefig(os.path.join(F,'figure2_registry_hr.png'),dpi=300); plt.close(fig)
# Fig 4 simulation intervals
si=json.load(open(os.path.join(R,'sim_intervals.json')))
fig,axs=plt.subplots(1,2,figsize=(7.4,3.4))
drops=[0,0.02,0.06]; xs=[0.40,0.56,0.74]
for mode,col,lab in (('co',C2,'Curve only'),('inf_default',C1,'Event count, default'),('inf_pinned',C3,'Event count, pinned')):
    cov=[statistics.mean(r['coverage'] for r in si if r['mode']==mode and r['cell']['drop']==d) for d in drops]
    wid=[statistics.mean(r['median_width'] for r in si if r['mode']==mode and r['cell']['drop']==d) for d in drops]
    sty=dict(marker='s',ls='--',ms=9,mfc='none',lw=2) if mode=='co' else dict(marker='o',ls='-',ms=4)
    axs[0].plot(xs,cov,color=col,label=lab,**sty); axs[1].plot(xs,wid,color=col,label=lab,**sty)
axs[0].axhline(0.95,ls=':',color=C3); axs[0].set_ylim(0.4,1.04); axs[0].set_ylabel('Coverage of the true HR'); axs[1].set_ylabel('Mean of cell median widths (fold)')
for a in axs: a.set_xlabel('Fraction censored (simulated)')
axs[0].legend(frameon=False,fontsize=7,loc='lower left')
fig.tight_layout(); fig.savefig(os.path.join(F,'figure4_simulation.png'),dpi=300); plt.close(fig)
print('ok')
