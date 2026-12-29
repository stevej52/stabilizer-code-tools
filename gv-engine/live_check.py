r"""Live check of sample cells on codetables.de (QECC.php?q=4&n=&k=), one request at a time, 4 s apart, generic client name.
Saves each page in .\live\, extracts lower, upper, construction header lines, last-modified date and any
existence-type wording; compares with the 4 Nov 2026 copy (Girard) and the map.  Writes live_check.csv."""
import csv, os, re, sys, time, html, urllib.request
HERE = os.getcwd()   # reads TABLE-ALL-BOUNDS.csv and writes live_check.csv in the current folder
LIVE = os.path.join(HERE, 'live')
os.makedirs(LIVE, exist_ok=True)
# TABLE_COPY_CSV: the frozen copy of the table to compare with (columns n, k, lower and upper bound).
G = {(int(r['n']), int(r['k'])): r for r in csv.DictReader(open(
    os.environ.get('TABLE_COPY_CSV') or sys.exit('Set TABLE_COPY_CSV to the frozen table copy (CSV).'),
    encoding='utf-8-sig', newline=''))}
A = {(int(r['n']), int(r['k'])): r for r in csv.DictReader(open(os.path.join(HERE, 'TABLE-ALL-BOUNDS.csv'), encoding='utf-8', newline=''))}
CELLS = [('+2', 104, 39), ('+2', 112, 41), ('+2', 113, 42), ('+2', 116, 40), ('+2', 124, 42),
         ('+1', 99, 14), ('+1', 99, 44), ('+1', 113, 40), ('+1', 127, 10), ('+1', 149, 40),
         ('+1', 139, 58), ('+1', 189, 58), ('+1', 186, 104), ('+1', 195, 38), ('+1', 222, 151),
         ('k=0', 250, 0), ('k=0', 256, 0), ('k=0', 200, 0), ('k=0', 150, 0), ('k=0', 117, 0),
         ('cm', 145, 35), ('cm', 235, 122), ('cm', 215, 5), ('cm', 161, 3), ('cm', 230, 1)]
KEYS = re.compile(r'(gilbert|varshamov|existence|exist|random|missing|not available|unknown|bound)', re.I)

def text_of(h):
    h = re.sub(r'<(script|style)[^>]*>.*?</\1>', '', h, flags=re.S)
    h = re.sub(r'<br\s*/?>|</p>|</div>|</tr>|</h\d>', '\n', h)
    h = re.sub(r'<[^>]+>', '', h)
    return html.unescape(h)

out = []
for (grp, n, k) in CELLS:
    url = 'http://www.codetables.de/QECC.php?q=4&n=%d&k=%d' % (n, k)
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0 (compatible; research-reader)'})
    try:
        raw = urllib.request.urlopen(req, timeout=40).read().decode('utf-8', 'replace')
    except Exception as e:
        out.append([grp, n, k, 'FETCH FAILED: %s' % e] + [''] * 9); print(out[-1], flush=True); time.sleep(4); continue
    open(os.path.join(LIVE, 'c_%d_%d.html' % (n, k)), 'w', encoding='utf-8').write(raw)
    t = text_of(raw)
    lo = re.search(r'lower bound:\s*(\d+)', t); up = re.search(r'upper bound:\s*(\d+)', t)
    lm = re.search(r'last modified:\s*([0-9-]+)', t)
    # construction block: text after 'Construction' up to 'last modified', without matrix rows
    blk = ''
    m = re.search(r'Construction(.*?)last modified', t, re.S)
    if m:
        lines = [l.strip() for l in m.group(1).split('\n') if l.strip() and not l.strip().startswith('[0') and not l.strip().startswith('[1 ')
                 and not re.match(r'^\[?[01 |]+\]?$', l.strip()) and 'stabilizer matrix' not in l]
        blk = ' / '.join(l[:110] for l in lines[:8])
    else:
        mm = re.search(r'upper bound:\s*\d+(.*?)(Notes|This page)', t, re.S)
        blk = 'NO CONSTRUCTION BLOCK: ' + ' '.join((mm.group(1) if mm else '').split())[:300]
    keys = sorted({x.lower() for x in KEYS.findall(blk)})
    g = G[(n, k)]; a = A[(n, k)]
    lo_v = int(lo.group(1)) if lo else None; up_v = int(up.group(1)) if up else None
    match = (lo_v == int(g['lower']) and up_v == int(g['upper']))
    best = max(int(a['gv_d']), int(a['yz_modeA_d']), int(a['yz_tight_d']))
    out.append([grp, n, k, lo_v, up_v, g['lower'], g['upper'], g['construction_missing'], 'yes' if match else 'NO',
                lm.group(1) if lm else '', ';'.join(keys), best, blk])
    print(out[-1][:12], blk[:160], flush=True)
    time.sleep(4)
with open(os.path.join(HERE, 'live_check.csv'), 'w', encoding='utf-8', newline='') as f:
    w = csv.writer(f)
    w.writerow(['group', 'n', 'k', 'live_lower', 'live_upper', 'copy_lower', 'copy_upper', 'copy_construction_missing',
                'matches_copy', 'last_modified', 'keywords_in_construction', 'our_bound_d', 'construction_text'])
    w.writerows(out)
