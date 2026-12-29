"""Turn the arXiv HTML (LaTeXML) page into plain text, keeping math as its LaTeX alttext.
Usage: python -I -B html2text.py in.html out.txt
"""
import re, html, sys

src, dst = sys.argv[1], sys.argv[2]
s = open(src, encoding="utf-8", errors="replace").read()
# replace <math ... alttext="..."> ... </math> by $alttext$
def mathrep(m):
    a = re.search(r'alttext="([^"]*)"', m.group(1))
    # keep the LaTeX entity-escaped here; unescape once at the very end,
    # so that '<' inside math is not mistaken for a tag
    return " $" + a.group(1).replace("<", "&lt;").replace(">", "&gt;") + "$ " if a else " [math] "
s = re.sub(r"<math([^>]*)>.*?</math>", mathrep, s, flags=re.S)
s = re.sub(r"<(script|style)[^>]*>.*?</\1>", "", s, flags=re.S)
s = re.sub(r"<(br|/p|/div|/h[1-6]|/li|/tr|/table|/figure)[^>]*>", "\n", s)
s = re.sub(r"<[^>]+>", "", s)
s = html.unescape(s)
s = re.sub(r"[ \t]+", " ", s)
s = re.sub(r"\n\s*\n+", "\n\n", s)
open(dst, "w", encoding="utf-8").write(s)
print(len(s))
