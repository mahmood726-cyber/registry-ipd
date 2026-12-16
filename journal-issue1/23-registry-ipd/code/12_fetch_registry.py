"""Fetch every harvested record from the ClinicalTrials.gov API v2 and save the modules used here
(arm groups, outcome measures, participant flow) to ../results/ctgov_api.json.gz with the fetch date. Post hoc."""
import json, gzip, os, time, datetime, urllib.request, urllib.parse
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, '..', 'results')
ids = list(json.load(gzip.open(os.path.join(R, 'harvested_inputs_full.json.gz'), 'rt', encoding='utf-8')))
fields = 'protocolSection.identificationModule.nctId,protocolSection.armsInterventionsModule.armGroups,resultsSection.outcomeMeasuresModule,resultsSection.participantFlowModule'
out = {}
for i in range(0, len(ids), 50):
    url = 'https://clinicaltrials.gov/api/v2/studies?' + urllib.parse.urlencode({'filter.ids': ','.join(ids[i:i+50]), 'fields': fields, 'pageSize': 100})
    j = json.load(urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'research-script/1.0'}), timeout=120))
    for s in j.get('studies', []):
        out[s['protocolSection']['identificationModule']['nctId']] = s
    time.sleep(1)
with gzip.open(os.path.join(R, 'ctgov_api.json.gz'), 'wt', encoding='utf-8') as fh:
    json.dump({'fetched': datetime.date.today().isoformat(), 'requested': len(ids), 'studies': out}, fh)
print(len(ids), 'requested', len(out), 'returned')
