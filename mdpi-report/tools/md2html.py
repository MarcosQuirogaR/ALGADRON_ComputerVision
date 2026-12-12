"""Minimal Markdown -> HTML (headings, paragraphs, lists, tables, bold/italic/code) for Word import.

Usage: python md2html.py out.html in1.md [in2.md ...]
"""
import html
import re
import sys
from pathlib import Path


def inline(s: str) -> str:
    s = html.escape(s, quote=False)
    s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
    s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s)
    s = re.sub(r"(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])", r"<i>\1</i>", s)
    return s


def convert(md: str) -> str:
    out, lines, i = [], md.split("\n"), 0
    while i < len(lines):
        ln = lines[i]
        if not ln.strip():
            i += 1; continue
        m = re.match(r"^(#{1,6})\s+(.*)", ln)
        if m:
            n = len(m.group(1)); out.append(f"<h{n}>{inline(m.group(2))}</h{n}>"); i += 1; continue
        if ln.strip() == "---":
            out.append("<hr>"); i += 1; continue
        if ln.lstrip().startswith("|"):
            rows = []
            while i < len(lines) and lines[i].lstrip().startswith("|"):
                cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not all(re.fullmatch(r":?-{2,}:?", c) for c in cells):
                    rows.append(cells)
                i += 1
            t = ['<table border="1" cellspacing="0" cellpadding="3" style="border-collapse:collapse;font-size:9pt">']
            for k, r in enumerate(rows):
                tag = "th" if k == 0 else "td"
                t.append("<tr>" + "".join(f"<{tag}>{inline(c)}</{tag}>" for c in r) + "</tr>")
            out.append("\n".join(t) + "</table>"); continue
        if re.match(r"^\s*([-*]|\d+\.)\s+", ln):
            items = []   # (indent, ordered, text)
            while i < len(lines) and lines[i].strip():
                mm = re.match(r"^(\s*)([-*]|\d+\.)\s+(.*)", lines[i])
                if mm:
                    items.append([len(mm.group(1)), mm.group(2)[0].isdigit(), inline(mm.group(3))])
                elif items:
                    items[-1][2] += " " + inline(lines[i].strip())
                i += 1
            h, stack = [], []          # stack of (indent, tag)
            for ind, ordered, txt in items:
                tag = "ol" if ordered else "ul"
                while stack and ind < stack[-1][0]:
                    h.append(f"</li></{stack.pop()[1]}>")
                if not stack or ind > stack[-1][0]:
                    h.append(f"<{tag}>"); stack.append((ind, tag))
                else:
                    h.append("</li>")
                h.append(f"<li>{txt}")
            while stack:
                h.append(f"</li></{stack.pop()[1]}>")
            out.append("".join(h)); continue
        para = []
        while i < len(lines) and lines[i].strip() and not re.match(r"^(#|\||\s*[-*]\s|\s*\d+\.\s|---)", lines[i]):
            para.append(lines[i].strip()); i += 1
        out.append(f"<p>{inline(' '.join(para))}</p>")
    return "\n".join(out)


if __name__ == "__main__":
    body = "\n".join(convert(Path(p).read_text(encoding="utf-8")) for p in sys.argv[2:])
    css = ("body{font-family:Calibri,Arial,sans-serif;font-size:10.5pt} h1{font-size:16pt} h2{font-size:13pt}"
           " h3{font-size:11pt} p,li{text-align:justify;margin:0 0 5pt 0} code{font-family:Consolas;font-size:9pt}")
    Path(sys.argv[1]).write_text(f'<!DOCTYPE html><html><head><meta charset="utf-8"><style>{css}</style></head>'
                                 f"<body>{body}</body></html>", encoding="utf-8")
