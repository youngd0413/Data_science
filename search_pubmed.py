import argparse
import json
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import pandas as pd
from pathlib import Path
parser = argparse.ArgumentParser(description="Refresh the PubMed search audit for the top 20 lncRNAs.")
parser.add_argument("rankings", type=Path)
parser.add_argument("output", type=Path)
args = parser.parse_args()
args.output.mkdir(parents=True, exist_ok=True)
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def get(endpoint,params):
 for attempt in range(3):
  try:
   with urllib.request.urlopen(base+endpoint+'?'+urllib.parse.urlencode(params),timeout=12) as response:
    data=response.read()
   time.sleep(.36)
   return data
  except Exception:
   if attempt==2: raise
   time.sleep(2+attempt)
r=pd.read_excel(args.rankings,sheet_name='All ranked')
r=r[r['rank']<=20]
syms=sorted(r.symbol.unique(),key=lambda s: (s not in ('PINCR','PURPL','CASC9','CASC2','LINC00173','NR2F1-AS1','TP53TG1','SOX2-OT'),s))
report={}
for symbol in syms:
 terms=[f'"{symbol}"[Title/Abstract]']
 if symbol=='PINCR':terms.append('"p53-induced noncoding RNA"[Title/Abstract]')
 query=' OR '.join(terms)
 try:
  j=json.loads(get('esearch.fcgi',dict(db='pubmed',term=query,retmode='json',retmax=20,sort='relevance')))['esearchresult']
  report[symbol]={'query':query,'count':j['count'],'ids':j['idlist']}
 except Exception as e:
  report[symbol]={'query':query,'error':str(e),'ids':[]}
 (args.output / "search.json").write_text(json.dumps(report,indent=2))
ids=list(dict.fromkeys(i for x in report.values() for i in x['ids']))
records={}
for k in range(0,len(ids),50):
 root=ET.fromstring(get('efetch.fcgi',dict(db='pubmed',id=','.join(ids[k:k+50]),retmode='xml')))
 for a in root.findall('PubmedArticle'):
  pmid=a.findtext('MedlineCitation/PMID')
  title=''.join(a.find('MedlineCitation/Article/ArticleTitle').itertext())
  ab=' '.join(''.join(e.itertext()) for e in a.findall('MedlineCitation/Article/Abstract/AbstractText'))
  records[pmid]={'title':title,'abstract':ab}
 (args.output / "articles.json").write_text(json.dumps(records,indent=2))
print(len(report),len(ids),len(records))
