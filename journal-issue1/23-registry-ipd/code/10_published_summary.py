"""Summarise results/published_rescore.json (20 high-confidence published-HR rows of the repository) -> results/published_summary.json"""
import json,os,statistics
H=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(H,'..','results')
r=json.load(open(os.path.join(R,'published_rescore.json'))); det=[x for x in r if x['determinable']]
o={'n':len(r),'n_determinable':len(det),'n_self_comparison_hr_exactly_1_in_repo':sum(1 for x in r if x['repo_recon_HR']==1),
   'repo_median_fold_all20':round(statistics.median(x['fold_repo'] for x in r),3),
   'determinable':{'median_fold_recon':round(statistics.median(x['fold_fixed'] for x in det),3),'median_fold_null':round(statistics.median(x['fold_null'] for x in det),3),
                   'within20_recon':sum(1 for x in det if x['fold_fixed']<1.2),'within20_null':sum(1 for x in det if x['fold_null']<1.2)}}
json.dump(o,open(os.path.join(R,'published_summary.json'),'w'),indent=1); print(o)
