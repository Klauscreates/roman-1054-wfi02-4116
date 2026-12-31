from pathlib import Path
import sys,numpy as np,csv,json,hashlib
H=Path(__file__).resolve().parent
S=H.parent/'roman1054_stamps'
A=H.parent/'roman1054_audit'
def read(path):return json.loads(path.read_text(encoding='utf8'))
def dump(path,obj):path.write_text(json.dumps(obj,indent=2,allow_nan=False),encoding='utf8')
def csvout(name,rows):
    with (H/name).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader();w.writerows(rows)
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()

