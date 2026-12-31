"""Run from the extracted evidence bundle. No remote calls or client accounts required."""
import subprocess,sys,os,hashlib,json,csv
from pathlib import Path
D=Path(__file__).resolve().parent
def read(n):return json.loads((D/n).read_text(encoding='utf8'))
def run(n):
 print('Running',n,flush=True)
 subprocess.run([sys.executable,'-B','-X','utf8',str(D/n)],cwd=D,check=True)
if __name__=='__main__':
 assert sys.flags.optimize==0,'Enable checks by running without -O'
 for k,h in read('inputs.json').items():assert hashlib.sha256((D/k).read_bytes()).hexdigest()==h,k
 for n in ['physical/sed.py','epochs/distance.py','epochs/luminosity.py','epochs/analyze.py','epochs/matches.py','epochs/wider.py','epochs/stress.py','epochs/extra.py','epochs/frames.py','epochs/chart.py']:run(n)
 def get(n):return read('epochs/'+n+'.json')
 c,s,w,x=get('check'),get('stress'),get('new_summary'),get('external_summary')
 assert (c['lists']['tables'],c['lists']['rows'],c['lists']['test']['registered_sep'])==(295,81065,[1,1,3])
 assert (c['reject']['raw25'],c['reject']['distinct25'],c['main']['distinct25'])==(8,3,0)
 assert (w['dates'],w['fixed'],w['co'],s['accepted'],s['control_pass'])==(76,42,0,34,5)
 assert (x['gps']['rows'],x['decaps']['rows'])==(31,115)
 assert abs(x['gps']['nearest']['sep']-2.824189)<1e-5 and abs(x['decaps']['nearest']['sep']-.923280)<1e-5
 assert abs(get('motion_test')['selected']['total']-2.547668)<1e-4
 for file in ['trajectories.csv','unmasked_tracks.csv']:
    rr=list(csv.DictReader((D/'epochs'/file).open(encoding='utf8')))
    assert next(r for r in rr if r['pc']=='100' and r['transverse_kms']=='30')['max_hits']=='0'
 print('VERIFIED: photometry scales, original list counts, VIRAC2 assignments, external queries, image peak counts, trial motions.')
