"""Look up refs 7 and 8 of the manuscript by arXiv identifier (arXiv API id lookup) and save title, all authors, version and date to results/arxiv_check.json.
verify_numbers.py then compares them with the reference list offline."""
import json, os, re, urllib.request
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, '..', 'results')
out = {}
for a in ('2511.01785', '2509.18141'):
    x = urllib.request.urlopen(urllib.request.Request('http://export.arxiv.org/api/query?id_list=' + a, headers={'User-Agent': 'reference-checker/1.0'}), timeout=30).read().decode('utf-8')
    e = x[x.index('<entry>'):]
    out[a] = {'id': re.search(r'<id>(.*?)</id>', e).group(1), 'title': ' '.join(re.search(r'<title>(.*?)</title>', e, re.S).group(1).split()),
              'authors': re.findall(r'<name>(.*?)</name>', e), 'published': re.search(r'<published>(.*?)</', e).group(1)}
json.dump(out, open(os.path.join(R, 'arxiv_check.json'), 'w', encoding='utf-8'), indent=1)
print(json.dumps(out, indent=1))
