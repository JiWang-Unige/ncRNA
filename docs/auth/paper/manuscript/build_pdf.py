#!/usr/bin/env python3
"""Render the AUTH manuscript (English or Chinese marked-up text) to HTML and PDF (headless Chrome).
  build_pdf.py <source .md> <out stem> [--lang en|zh] [--supp]
Markup: '# ' title, '@authors ...', '## ' / '### ' headings, paragraphs starting with '{LABEL}', '[[FIGn]]' / '[[FIGSn]]'
(figure + its legend '{Fn}' / '{FSn}' taken from the 'Figure legends' section, which is not printed separately),
'[[TABLEn]]' / '[[TABLESn]]' (HTML from tables_<lang>.html, block '<!-- TABLEn -->'), numbered reference lines.
"""
import base64
import html
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(HERE, "..", "figs", "out")
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"

CSS = """
@page { size: A4; margin: 18mm 18mm 18mm 18mm; }
:root { --ink: #111; --ink2: #555; --rule: #d9d9d4; --accent: #2a78d6; }
html { background: #fff; }
body { font-family: %(font)s; font-size: 10pt; line-height: 1.45; color: var(--ink); margin: 0; }
h1 { font-size: 17pt; line-height: 1.25; margin: 0 0 6pt 0; font-weight: 700; }
.authors { color: var(--ink2); font-size: 9.5pt; margin-bottom: 14pt; }
h2 { font-size: 11.5pt; margin: 16pt 0 5pt 0; padding-top: 3pt; border-top: 1px solid var(--rule); }
h3 { font-size: 10.2pt; margin: 11pt 0 3pt 0; }
p { margin: 0 0 6pt 0; text-align: justify; hyphens: auto; }
.lab { color: #9a9a94; font-size: 7pt; font-family: Menlo, monospace; margin-right: 4pt; vertical-align: 1pt; }
.abstract p { font-weight: 500; }
figure { margin: 10pt 0 12pt 0; page-break-inside: avoid; }
figure img { width: 100%%; display: block; }
figcaption { font-size: 8.4pt; line-height: 1.38; color: #222; margin-top: 4pt; text-align: justify; }
table { border-collapse: collapse; width: 100%%; font-size: 8.2pt; margin: 6pt 0 4pt 0; }
tr { page-break-inside: avoid; break-inside: avoid; }
th, td { border-bottom: 1px solid var(--rule); padding: 3pt 4pt; text-align: left; vertical-align: top; }
th { border-bottom: 1.2px solid #888; font-weight: 600; }
.tcap { font-size: 8.6pt; margin-top: 10pt; break-after: avoid; page-break-after: avoid; }
.tnote { font-size: 7.6pt; color: var(--ink2); margin-bottom: 10pt; }
ol.refs { font-size: 8.4pt; padding-left: 18pt; }
ol.refs li { margin-bottom: 2pt; }
.draft { color: #b04a14; font-size: 8pt; margin-bottom: 8pt; }
"""


def inline(s):
    s = html.escape(s, quote=False)
    s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s)
    s = re.sub(r"(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])", r"<i>\1</i>", s)
    return s


def img64(path):
    return "data:image/png;base64," + base64.b64encode(open(path, "rb").read()).decode()


def main():
    src, stem = sys.argv[1], sys.argv[2]
    lang = "zh" if "--lang" in sys.argv and sys.argv[sys.argv.index("--lang") + 1] == "zh" else "en"
    text = open(src, encoding="utf-8").read()
    tables = {}
    tpath = os.path.join(HERE, f"tables_{lang}.html")
    if os.path.exists(tpath):
        for m in re.finditer(r"<!-- (TABLE\w+) -->(.*?)<!-- END -->", open(tpath, encoding="utf-8").read(), re.S):
            tables[m.group(1)] = m.group(2)
    # legends
    legends = {}
    if re.search(r"^## (Figure legends|图注)\s*$", text, re.M):
        head, leg = re.split(r"^## (?:Figure legends|图注)\s*$", text, maxsplit=1, flags=re.M)
        body_rest = ""
        if re.search(r"^## ", leg, re.M):
            leg, body_rest = re.split(r"(?=^## )", leg, maxsplit=1, flags=re.M)
        for m in re.finditer(r"^\{(F\w+)\}\s*(.+?)(?=^\{F|\Z)", leg, re.M | re.S):
            legends[m.group(1)] = m.group(2).strip()
        text = head + body_rest
    out, para, in_refs, in_abstract = [], [], False, False

    def flush():
        if not para:
            return
        t = " ".join(x.strip() for x in para)
        m = re.match(r"^\{([\w-]+)\}\s*(.*)$", t)
        lab = f'<span class="lab">[{m.group(1)}]</span>' if m else ""
        out.append(f"<p>{lab}{inline(m.group(2) if m else t)}</p>")
        para.clear()

    for line in text.splitlines():
        s = line.rstrip()
        if not s.strip():
            flush()
            continue
        if s.startswith("# "):
            flush()
            out.append(f"<h1>{inline(s[2:])}</h1>")
        elif s.startswith("@authors"):
            flush()
            out.append(f'<div class="authors">{inline(s[8:].strip())}</div>')
        elif s.startswith("## "):
            flush()
            if in_abstract:
                out.append("</div>")
                in_abstract = False
            if in_refs:
                out.append("</ol>")
                in_refs = False
            title = s[3:].strip()
            out.append(f"<h2>{inline(title)}</h2>")
            if title in ("Abstract", "摘要"):
                out.append('<div class="abstract">')
                in_abstract = True
            if title in ("References", "参考文献"):
                out.append('<ol class="refs">')
                in_refs = True
        elif s.startswith("### "):
            flush()
            out.append(f"<h3>{inline(s[4:])}</h3>")
        elif re.match(r"^\[\[(FIGS?\d+)\]\]$", s):
            flush()
            key = re.match(r"^\[\[(FIGS?\d+)\]\]$", s).group(1)
            num = key[3:] if key.startswith("FIGS") else key[3:]
            fname = ("FigS" + key[4:]) if key.startswith("FIGS") else ("Fig" + key[3:])
            lkey = ("FS" + key[4:]) if key.startswith("FIGS") else ("F" + key[3:])
            cap = legends.get(lkey, "")
            out.append(f'<figure><img src="{img64(os.path.join(FIGS, fname + ".png"))}"/><figcaption><span class="lab">[{lkey}]</span>{inline(cap)}</figcaption></figure>')
        elif re.match(r"^\[\[(TABLES?\d+)\]\]$", s):
            flush()
            out.append(tables.get(re.match(r"^\[\[(TABLES?\d+)\]\]$", s).group(1), "<p>[table missing]</p>"))
        elif in_refs and re.match(r"^\d+\.\s", s):
            item = re.sub(r"^\d+\.\s", "", s)
            out.append(f"<li>{inline(item)}</li>")
        else:
            para.append(s)
    flush()
    if in_refs:
        out.append("</ol>")
    font = ('"PingFang SC", "Hiragino Sans GB", "Helvetica Neue", Arial, sans-serif' if lang == "zh"
            else '"Helvetica Neue", Helvetica, Arial, sans-serif')
    doc = (f'<!doctype html><html lang="{lang}"><head><meta charset="utf-8"><title>{os.path.basename(stem)}</title>'
           f"<style>{CSS % {'font': font}}</style></head><body>" + "\n".join(out) + "</body></html>")
    open(stem + ".html", "w", encoding="utf-8").write(doc)
    subprocess.run([CHROME, "--headless=new", "--disable-gpu", "--no-pdf-header-footer", f"--print-to-pdf={stem}.pdf",
                    "file://" + os.path.abspath(stem + ".html")], check=True, capture_output=True)
    print("wrote", stem + ".pdf")


if __name__ == "__main__":
    main()
