"""Check, for the first 10 of the 20 'high-confidence published HR' rows, whether the repository's published HR value appears next to an HR phrase in the PubMed abstract (fetched 9 Dec 2026 through the PubMed tool; saved as results/pubmed_abstracts_10.json). Output: results/pubmed_check10.json"""
import json,re,os
H=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(H,'..','results')
d=json.load(open(os.path.join(R,'pubmed_abstracts_10.json')))
pub={r['pmid']:r for r in json.load(open('C:/Projects/registry-ipd/realipd/cohort_pubmed_validation.json'))['rows'] if r.get('hr_high_confidence')}
out=[]
for a in d['articles']:
    p=a['identifiers']['pmid']; ab=a.get('abstract') or ''; v=pub[p]['published_HR']
    pats=[f"{v:.2f}", f"{v:.1f}" if abs(v*10-round(v*10))<1e-9 else None]
    ctx=[]
    for m in re.finditer(r'(hazard ratio|HR|hazard)', ab):
        w=ab[m.start():m.start()+90]
        if any(x and re.search(r'(?<![0-9.])'+re.escape(x)+r'(?![0-9])',w) for x in pats): ctx.append(w.replace('\n',' '))
    others=[ab[m.start():m.start()+70].replace('\n',' ') for m in re.finditer(r'(hazard ratio|HR)',ab)]
    out.append({'pmid':p,'nct':pub[p]['nct'],'repo_published_HR':v,'recon_HR_repo':pub[p]['recon_HR'],'value_found_next_to_HR_phrase':bool(ctx),'context':ctx[:2],'n_HR_phrases_in_abstract':len(others),'other_HR_phrases':others[:4],'article_types':a.get('article_types'),'title':a['title']})
json.dump(out,open(os.path.join(R,'pubmed_check10.json'),'w'),indent=1)
for o in out: print(o['pmid'],o['nct'],o['repo_published_HR'],o['value_found_next_to_HR_phrase'],o['n_HR_phrases_in_abstract'],'|',(o['context'] or o['other_HR_phrases'])[:2])
