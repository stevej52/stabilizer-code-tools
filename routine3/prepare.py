"""Freeze local inputs. Run from ROUTINE3 only, before the control suite."""
from pathlib import Path
import sys, os
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import limits
import ast, json, hashlib, csv
B = HERE.parent
C,A,X,S,V = [B/('MAP2-'+t) for t in ('COVER2','ONECHECK','CONX','SHORTEN','SHORTEN3')]
DEST = HERE/'vendor'
manifest = {}
def sha(z):
    return hashlib.sha256(z).hexdigest()
def get(p):
    return json.loads(p.read_bytes())
def rd(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def put(name, z, src):
    p = HERE/name
    assert p.resolve().is_relative_to(HERE)
    p.parent.mkdir(exist_ok=True, parents=True)
    if not p.exists() or p.read_bytes()!=z:
        p.write_bytes(z)
    assert p.read_bytes()==z
    manifest[p.relative_to(HERE).as_posix()] = [str(src),sha(z)]
def cp(p,name=None):
    put(name or Path('vendor',p.parent.name,p.name),p.read_bytes(),p)
def copyset(folder,names):
    for file in names.split():
        cp(folder/file, Path('vendor',folder.name,file))
def assemble(name,header,sets):
    # Copy functions verbatim, omit all top-level work and job-specific global paths.
    text=header+'\n'
    for p,functions in sets:
        source=p.read_text(encoding='utf-8-sig')
        found={t.name:t for t in ast.parse(source).body if isinstance(t,ast.FunctionDef)}
        text+='\n# '+str(p.relative_to(B))+'\n'
        for func in functions.split():
            t=found[func]
            text+='\n'.join(source.splitlines()[t.lineno-1:t.end_lineno])+'\n'
    compile(text,name,'exec')
    put(name,text.encode(),'verbatim functions from vendor/ with local imports')
def main():
    copyset(C,'engine.py small.py show_child.py verify_child.py inventory.py compute.cpp compute.dll radius.cpp radius.dll shortlow.cpp shortlow.dll PROOF.md PARENTS.csv PARTIAL.csv')
    copyset(S,'linear.py')
    copyset(A,'linear.py engine.py process.py quad.py comm.py audit.py verify_result.py labelcheck.cpp labelcheck.exe METHOD.md ALGEBRA.md ONECHECK.csv controls.json control-positive.txt control-random.txt')
    copyset(V,'verify.py table.py')
    copyset(V,'distances-b.json parents-b.json')
    E=B/'MAP2-ENGINE-ALL'
    copyset(E,'PARENTS-AUDIT.csv ROWS.csv')
    eng=Path(os.environ['ENGINE_RECORDS'])  # folder of the map engine's parent matrices and witnesses
    for r in rd(E/'PARENTS-AUDIT.csv'):
        path=eng/'parents'/(r['matrix']+'.txt')
        assert sha(path.read_bytes())==r['matrix_sha256']
        cp(path,Path('vendor',E.name,'parents',path.name))
    seen=set()
    for r in rd(E/'ROWS.csv'):
        path=eng/'wit'/Path(r['witness_file']).name
        if path in seen:continue
        assert sha(path.read_bytes())==r['witness_sha256']
        cp(path,Path('vendor',E.name,'wit',path.name))
        seen.add(path)
    cp(B/'MAP2-REBUILD/proofs/3d9d41759f8a4335baadf32915c55c9b468fe564a3340d4f9a496b1f040dc45d.json','vendor/R0253.json')
    copyset(X,'binary.py child.py bound.py reach.py decide.py family.py inputs.py THEOREM.md CONX.csv COVER.csv parents.json half1.json half2.json gal_exact.json obstructionGAL213.json gal_bounds.json')
    copyset(X,'gal_exact.py obstruction.py gal_bounds.py quartic.py smallproof.py')
    for u in ('214','222'):
        cp(B/f'CAND6/perm-g{u}.json',f'vendor/perm-g{u}.json')
    cp(B/'CUT256/SIZES.csv','vendor/SIZES.csv')
    cp(X/'binary.py','binary.py')
    cp(S/'linear.py','pauli.py')
    cp(V/'verify.py','checks.py')
    assemble('cut.py',"""from pauli import *
import ctypes as ct
D=Path(__file__).resolve().parent/'vendor'/'MAP2-COVER2'
U64=ct.c_uint64
lib=ct.CDLL(str(D/'compute.dll'))
lib.masks.argtypes=[ct.c_int,ct.c_void_p,ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p]
lib.masks.restype=None
L=ct.CDLL(str(D/'radius.dll'))
L.six.argtypes=[ct.c_int,ct.c_void_p]
L.seven.argtypes=[ct.c_int,ct.c_int,ct.c_void_p]
short=ct.CDLL(str(D/'shortlow.dll'))
short.test.argtypes=[ct.c_int,ct.c_int,ct.c_void_p]
from math import comb
def flip(n,x):return (x>>n)|((x&((1<<n)-1))<<n)""",[
        (C/'engine.py','scan'),(C/'small.py','group fill check_masks'),
        (C/'verify_child.py','independent check_rows checksum low'),
        (C/'inventory.py','stable')])
    assemble('addition.py',"""from pathlib import Path
import collections, itertools as it, random, re
import checks as v
from operator import xor
from functools import reduce as fold""",[
        (V/'table.py','parse'),(A/'linear.py','swap wt reduce check solve small'),
        (A/'engine.py','readbits'),(A/'process.py','witness contradiction'),
        (A/'quad.py','quotient encode polar ranktest half'),(A/'comm.py','coefficients')])
    assemble('repair.py',"""from binary import *
from fractions import Fraction as F
from functools import cache""",[
        (X/'child.py','variants single errors lowchild'),(X/'bound.py','lp veto'),
        (X/'reach.py','canonical coset_checks')])
    controls=get(A/'controls.json')
    path=Path(controls['source'])
    assert sha(path.read_bytes())==controls['sha256']
    cp(path,'fixtures/table125.html')
    for t,p in {
        '118_58_12':'GEAR1/threshold/base-short@2290.3/n118_k58_c_wheel.txt',
        '126_82_9':'CHORD2/final/126_82_9/n126_k82_c_hands.txt',
        '75_43_8':'WAVE1/candidates/n75_k43_c_wave75k43.txt',
        '218_176_8':'PRODUCE1/produce3/mitm/p3t03/n218_k176_num1962144681/n218_k176_c_twisted_1962144681.txt',
        '133_112_5':'ARITH-RING/proofs/n133_k112_c_mix130_37384_2.txt',
        '125_112_4':'MAP2-ONECHECK/control-positive.txt',
        '173_151_5':'MAP2-SHORTEN3/checks/CRICK255_173_151.txt',
        '221_185_7':'MAP2-CONX/checks/CT256_222_221_e1.txt'
    }.items():cp(B/p,'fixtures/'+t+'.txt')
    for r in rd(X/'CONX.csv'):
        if r['verdict']=='reached':
            f=r['check_file']
            cp(X/f,'vendor/MAP2-CONX/'+f)
            cp(X/r['evidence'],'vendor/MAP2-CONX/'+r['evidence'])
    for row in rd(A/'ONECHECK.csv'):
        r=get(A/row['details'])
        paths=[row['parent_file'],row['details']]
        assert sha((A/paths[0]).read_bytes())==r['sha']
        if row['certificate']:paths.append(row['certificate'])
        if row['method'] in ['odd','halves','bounded']:
            paths.append(r.get('odd_file',r['prefix']))
        if row['method']=='comm':
            q=Path(row['certificate'])
            paths.extend([q.with_suffix('.coords'),q.with_suffix('.labels')])
            paths.append(q.with_suffix('.bin') if get(A/q)['own_words'] else q.parent/(row['parent_id']+'.bin'))
        for f in paths:
            cp(A/f,Path('vendor',A.name,f))
    for r in rd(C/'PARENTS.csv'):
        assert sha((C/r['matrix_file']).read_bytes())==r['sha256']
        for key in ['matrix_file','weight_file','distance_file']:
            cp(C/r[key], Path('vendor',C.name,r[key]))
    (HERE/'SOURCES.json').write_text(json.dumps(manifest,indent=1)+'\n',encoding='utf-8')
    print('copied',len(manifest),limits.usage())
if __name__=='__main__':main()
