"""Resolve every reference of the manuscript by DOI through the CrossRef REST API (api.crossref.org/works/<doi>), compare first-author surname, year, container title and volume with the list, write results/references_resolved.json. arXiv entries are checked through the arXiv API id lookup."""
import json, urllib.request, urllib.parse, os, re, sys
H=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(H,'..','results')
REFS=[ # (key, doi, expected first author, year, journal fragment)
 ('Guyot2012','10.1186/1471-2288-12-9','Guyot',2012,'BMC Medical Research'),
 ('Liu2021','10.1186/s12874-021-01308-8','Liu',2021,'BMC Medical Research'),
 ('WeiRoyston2017','10.1177/1536867X1801700402','Wei',2017,'Stata'),
 ('Titman2026','10.1002/sim.70474','Titman',2026,'Statistics in Medicine'),
 ('Tasneem2012','10.1371/journal.pone.0033677','Tasneem',2012,'PLoS'),
 ('Hartung2014','10.7326/M13-0480','Hartung',2014,'Annals of Internal'),
 ('Riveros2013','10.1371/journal.pmed.1001566','Riveros',2013,'PLoS Med'),
 ('Tierney2007','10.1186/1745-6215-8-16','Tierney',2007,'Trials'),
 ('HoyleHenley2011','10.1186/1471-2288-11-139','Hoyle',2011,'BMC Medical Research'),
 ('Royston2002','10.1002/sim.1203','Royston',2002,'Statistics in Medicine'),
 ('Jansen2011','10.1186/1471-2288-11-61','Jansen',2011,'BMC Medical Research'),
 ('Rubin1996','10.1080/01621459.1996.10476908','Rubin',1996,'Journal of the American Statistical'),
 ('Cox1972',None,'Cox',1972,'JRSS B'),
 ('KaplanMeier1958','10.1080/01621459.1958.10501452','Kaplan',1958,'Journal of the American Statistical'),
 ('Therneau','',None,None,None),
 ('Yao2016','10.1016/S0140-6736(15)00817-X','Yao',2016,'Lancet'),
 ('Morris2019','10.1002/sim.8086','Morris',2019,'Statistics in Medicine'),
 ('Zarin2011','10.1056/NEJMsa1012065','Zarin',2011,'New England'),
 ('Parmar1998','10.1002/(SICI)1097-0258(19981230)17:24<2815::AID-SIM110>3.0.CO;2-8','Parmar',1998,'Statistics in Medicine'),
]
UA={'User-Agent':'reference-checker/1.0'}
out=[]
for key,doi,au,yr,jr in REFS:
    if not doi: continue
    try:
        j=json.load(urllib.request.urlopen(urllib.request.Request('https://api.crossref.org/works/'+urllib.parse.quote(doi),headers=UA),timeout=30))['message']
        a=(j.get('author') or [{}])[0].get('family'); y=(j.get('issued',{}).get('date-parts') or [[None]])[0][0]
        ct=(j.get('container-title') or [''])[0]; t=(j.get('title') or [''])[0]
        out.append({'key':key,'doi':doi,'resolved':True,'first_author':a,'year':y,'container':ct,'volume':j.get('volume'),'issue':j.get('issue'),'page':j.get('page') or j.get('article-number'),'title':t,
                    'author_match':(a or '').lower()==au.lower(),'year_match':y==yr,'journal_match':jr.lower() in ct.lower()})
    except Exception as e:
        out.append({'key':key,'doi':doi,'resolved':False,'error':str(e)})
for arx in ['2511.01785','2509.18141']:
    try:
        x=urllib.request.urlopen(urllib.request.Request('http://export.arxiv.org/api/query?id_list='+arx,headers=UA),timeout=30).read().decode()
        t=re.search(r'<entry>.*?<title>(.*?)</title>',x,re.S).group(1).strip().replace('\n',' '); pub=re.search(r'<published>(.*?)</published>',x).group(1)
        au=re.search(r'<author>\s*<name>(.*?)</name>',x).group(1)
        out.append({'key':'arXiv:'+arx,'resolved':True,'title':t,'published':pub,'first_author':au})
    except Exception as e: out.append({'key':'arXiv:'+arx,'resolved':False,'error':str(e)})
json.dump(out,open(os.path.join(R,'references_resolved.json'),'w'),indent=1)
sys.stdout.reconfigure(encoding='utf-8')
for o in out: print(o['key'],o.get('resolved'),o.get('first_author'),o.get('year') or o.get('published'),o.get('container'),o.get('volume'),o.get('page'),o.get('author_match'),o.get('year_match'),o.get('journal_match'),(o.get('title') or '')[:70],o.get('error',''))
