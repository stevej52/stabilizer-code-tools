"""Bind the original ONECHECK all() routine to a limited in-memory output buffer."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import limits
import hashlib, json, subprocess, os
D=Path(__file__).resolve().parent
src=D.parent/'MAP2-ONECHECK'/'join.cpp'
V=D/'vendor'/'MAP2-ONECHECK'
orig=src.read_bytes()
(V/'join.cpp').write_bytes(orig)
text=orig.decode('ascii')
begin=text.index('inline void writepair')
end=text.index('inline int cnt')
head=text[:begin].replace('ofstream out;','')
main=text[end:text.index('// Given candidate sets')]
# Keep the original enumerator and ten-bit site convention. Retain at most
# cap records even for highly degenerate inputs. This library is single-threaded.
interface=r"""
U *output;
U capacity;
struct Saturated{};
inline void writepair(U a,U b) {
    if (sent>=capacity) throw Saturated{};
    output[2*sent]=a;
    output[2*sent+1]=b;
    ++sent;
}
"""
tail=r"""
extern "C" __declspec(dllexport) int short_words(int N, int W, const U* columns,
                                                 U cap, U* pairs, U* info){
    if(N<1 || N>256 || W<1 || W>8 || W>N || cap>200000) return 9;
    n=N; w=W; q=3; half=n/2; sent=queries=0; output=pairs; capacity=cap;
    U vol=0;
    for(int i=1;i<=w/2;++i) vol+=choose(n,i);
    if(vol>26000000) return 8;
    for(int i=0;i<n;++i) for(int a=1;a<=q;++a) s[i][a]=columns[3*i+a-1];
    int result=0;
    try { all(); }
    catch(const Saturated&) { result=1; }
    catch(...) { result=7; }
    info[0]=sent; info[1]=queries; info[2]=pool.size();
    vector<Item>().swap(pool);
    vector<I>().swap(head);
    vector<I>().swap(linkp);
    output=nullptr;
    return result;
}
"""
out=V/'bounded_join.cpp'
out.write_text(head+interface+main+tail,encoding='ascii')
env=dict(os.environ,TEMP=str(V),TMP=str(V))
subprocess.run(['cmd.exe','/d','/c','call compile.cmd'],env=env,cwd=V,check=True,
               creationflags=subprocess.BELOW_NORMAL_PRIORITY_CLASS,timeout=90)
tags={f:hashlib.sha256((V/f).read_bytes()).hexdigest() for f in
      ['join.cpp','bounded_join.cpp','bounded_join.dll','compile.cmd']}
(D/'join_hashes.json').write_text(json.dumps(tags,indent=2)+'\n',encoding='ascii')
print(limits.usage())
