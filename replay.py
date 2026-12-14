"""Reproduce both held-constant traffic replays, with pinned input hashes."""
import argparse
import csv
import hashlib
import json
import runpy
import statistics
import urllib.request
import xml.etree.ElementTree as ET
from fractions import Fraction as F
from pathlib import Path

here=Path(__file__).resolve().parent
p=runpy.run_path(str(here/'plan.py'))
verify=runpy.run_path(str(here/'check.py'))['verify']
dispatcher=runpy.run_path(str(here/"dispatch.py"))
abilene='cornell-netlab/yates/926bd89e75d884253c41fbe99c9b5eaf7ad3065b/data/demands/actual/abilene.txt'
geant='iamtcs/GSASN/b831f7b67ad1a8b3bbb8462f4b25925bdddd1f41/geant/traffic-matrices/'
hashes=[
  "f3ef3abaa6e48b3dbf97605b35b51cb361d76e65",
  "e928116ee61243beebdafe6b76d7efdf37b9fa74",
  "ef80018576809aa94dbe446278adfb0a517f7149",
  "28103b0c750db2f0a2ed74426b00aaee2809a795",
  "58afaa16ec787b040f9c567e78cf49548abe4a8b",
  "361cb3c6c2ba009a962a24b2a46f2ee74da26fef",
  "8c2d3376f1764206ca79f0a5f85790fe4b8afab4",
  "a2a9c3015d8c8dc1ee0ce0adf588ada30e01f86f",
  "748f19a38b8b1ac67c52fcfdbf480b5858a46098",
  "ae95667b0f33fc131a9c3dedcba7a8920b31c458",
  "6cacf3a11caa40062b76675c12d2eceed1b839f0",
  "e962dffb647a9802b0d45b42acae9c2934864342"
]

def data(folder,path,sha,download):
    file=folder/Path(path).name
    if not file.exists() and download:
        url='https://raw.githubusercontent.com/'+path
        with urllib.request.urlopen(url,timeout=30) as response:
            payload=response.read()
    else: payload=file.read_bytes()
    if hashlib.sha1(b'blob '+str(len(payload)).encode()+b'\0'+payload).hexdigest()!=sha:
        raise ValueError('Git blob does not match pinned trace '+path)
    if not file.exists(): file.write_bytes(payload)
    return payload

def matrices(folder,download):
    raw=data(folder,abilene,'426f4afc89670eb009048011765f488b4f860a17',download)
    rows=raw.decode().splitlines()
    if len(rows)!=36: raise ValueError("wrong snapshot count")
    for j,row in enumerate(rows):
        v=[round(F(a)) for a in row.split()]
        if len(v)!=144: raise ValueError("wrong Abilene size")
        yield 'Abilene',str(j+1),[v[k:k+12] for k in range(0,len(v),12)]
    for j,sha in enumerate(hashes):
        minute=30+15*j
        stamp=f'{minute//60:02d}-{minute%60:02d}'
        root=ET.fromstring(data(folder,geant+'IntraTM-2005-01-01-'+stamp+'.xml',sha,download))
        m=p['zeros'](23)
        for s in root.findall('.//src'):
            for entry in s:
                m[int(s.get('id'))-1][int(entry.get('id'))-1]=round(1000*F(entry.text))
        yield 'GEANT',stamp,m


def replay(folder,download=False,save=None):
    records=[]
    for name,j,w in matrices(folder,download):
        a=p['solve'](w)
        verify(w,a)
        dispatcher["simulate"](w,a,dispatcher["build"](w,a))
        n=len(w)
        if save:
            (save/f'{name}-{j}.json').write_text(json.dumps(w)+'\n')
            (save/f'{name}-{j}-plan.json').write_text(json.dumps(a)+'\n')
        relay=sum(z for i,h,k,z in a['routes'])
        weight=sum(map(sum,w))*a['multiplier']
        records.append([name,j,n,a['degree'],a['best_direct'],a['rate'],a['method'],
                        str(F(relay,weight)),len(a['routes'])])
    return records


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('directory',type=Path,help='directory for the original input data')
    ap.add_argument('--download',action='store_true',help='fetch missing public GitHub files')
    ap.add_argument('--save',type=Path,help='optional output directory for every plan and input')
    ap.add_argument('--csv',type=Path,default=Path('replay.csv'))
    args=ap.parse_args()
    args.directory.mkdir(exist_ok=True,parents=True)
    if args.save: args.save.mkdir(exist_ok=True,parents=True)
    rows=replay(args.directory,args.download,args.save)
    with args.csv.open('w',newline='') as f:
        out=csv.writer(f)
        out.writerow('dataset snapshot nodes slots best_direct planned method relay_fraction routes'.split())
        out.writerows(rows)
    for dataset in ['Abilene','GEANT']:
        group=[r for r in rows if r[0]==dataset]
        means=[float(statistics.mean(F(r[i]) for r in group)) for i in (4,5,7)]
        print(dataset,len(group),'plans verified. Mean direct, planned, relayed fraction:',*means)
