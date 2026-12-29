"""Copy the CONX paired-axis routines without original entry points or output paths."""
from pathlib import Path
import sys, ast
sys.path.insert(0,str(Path(__file__).resolve().parent))
import limits
import json,hashlib
from prepare import X,HERE
def build():
    here=HERE/'vendor/MAP2-CONX'
    paths='axes.py six.py gal.py minproj.py cover6.cpp cover6.exe gal_bounds.py quartic.py obstruction.py points.py'.split()
    hashes={}
    for name in paths:
        z=(X/name).read_bytes()
        dest=here/name
        if dest.exists():assert dest.read_bytes()==z
        else:dest.write_bytes(z)
        hashes[name]=hashlib.sha256(z).hexdigest()
    header="""from binary import *
import collections,sys,time
from itertools import accumulate
parents={}
F=[1]
for i in range(254):
    F.append((F[-1]<<1)^(0x11d if F[-1]&128 else 0))
assert len(set(F))==255
"""
    for name,func in [('axes.py','tr combine_space split outer Axis'),
                      ('six.py','liftkey Wrank wedge'),('quartic.py','trace'),('gal.py','field spaces'),
                      ('gal_bounds.py','founders'),('obstruction.py','gram_from_w guarantee')]:
        raw=(here/name).read_text(encoding='utf8')
        header+='\n# MAP2-CONX/'+name+'\n'
        for item in ast.parse(raw).body:
            if isinstance(item,(ast.FunctionDef,ast.ClassDef)) and item.name in func.split():
                header+='\n'.join(raw.splitlines()[item.lineno-1:item.end_lineno])+'\n'
    (HERE/'paired.py').write_text(header,encoding='utf8')
    raw=(here/'points.py').read_text(encoding='utf8')
    text='from binary import *\nimport collections\nparents={}\n'+raw[raw.index('def wedge'):raw.index('    def write_vol')]
    (HERE/'points.py').write_text(text,encoding='utf8')
    (HERE/'paired_hashes.json').write_text(json.dumps(hashes,indent=1)+'\n',encoding='ascii')
if __name__=='__main__':build()
