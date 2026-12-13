"""Convert main.typ (the subset of Typst used in this manuscript) to HTML for Word.

The HTML is opened by Word (tools/html2docx.ps1) and saved as .docx, so that
co-authors can edit and comment the manuscript in Word. Figures, tables,
headings, lists, cross-references (Figure/Table/Section numbers), numbered
citations in order of first appearance, simple inline maths and the
reference list (MDPI style, from references.bib) are converted. Layout
details of the MDPI template (front-page side bar, line numbers) are not.

Usage: python typ2html.py main.typ out.html
"""

from __future__ import annotations

import html
import re
import sys
from pathlib import Path

# ----------------------------------------------------------------- scanning


def match_close(s: str, i: int) -> int:
    """Index of the bracket closing s[i] ('(' or '['), skipping strings and nesting."""
    pairs = {"(": ")", "[": "]", "{": "}"}
    stack = [pairs[s[i]]]
    j = i + 1
    in_str = False
    while j < len(s):
        c = s[j]
        if in_str:
            if c == "\\":
                j += 2
                continue
            if c == '"':
                in_str = False
        elif c == "\\":
            j += 2
            continue
        elif c == '"' and stack[-1] == ")":      # strings only inside code ( )
            in_str = True
        elif c in pairs:
            stack.append(pairs[c])
        elif c == stack[-1]:
            stack.pop()
            if not stack:
                return j
        j += 1
    raise ValueError(f"unbalanced bracket at {i}: {s[i:i + 60]!r}")


def split_args(s: str) -> list[str]:
    """Split a Typst argument list on top-level commas."""
    out, depth, cur, in_str, j = [], 0, [], False, 0
    while j < len(s):
        c = s[j]
        if in_str:
            cur.append(c)
            if c == "\\":
                cur.append(s[j + 1]); j += 2; continue
            if c == '"':
                in_str = False
        elif c == '"' and depth == 0 or (c == '"' and depth > 0 and False):
            in_str = True; cur.append(c)
        elif c in "([{":
            depth += 1; cur.append(c)
        elif c in ")]}":
            depth -= 1; cur.append(c)
        elif c == "," and depth == 0:
            out.append("".join(cur).strip()); cur = []
        else:
            if c == "\\" and depth > 0:
                cur.append(c); cur.append(s[j + 1]); j += 2; continue
            cur.append(c)
        j += 1
    if "".join(cur).strip():
        out.append("".join(cur).strip())
    return out


# ----------------------------------------------------------------- bibliography

ACC = {"'": "\u0301", "`": "\u0300", "^": "\u0302", '"': "\u0308", "~": "\u0303", "c": "\u0327", "v": "\u030c"}


def delatex(s: str) -> str:
    s = re.sub(r"\{\\(['`^\"~cv])\{?\\?([A-Za-z])\}?\}",
               lambda m: __import__("unicodedata").normalize("NFC", m.group(2) + ACC[m.group(1)]), s)
    s = re.sub(r"\\(['`^\"~])\{?([A-Za-z])\}?",
               lambda m: __import__("unicodedata").normalize("NFC", m.group(2) + ACC[m.group(1)]), s)
    s = s.replace("\\&", "&").replace("--", "–").replace("~", "\u00a0")
    s = re.sub(r"\\textendash\s*", "–", s)
    s = re.sub(r"\\(itshape|em|textit)\s*", "", s).replace("$\\ell_1$", "ℓ1")
    return s.replace("{", "").replace("}", "")


def parse_bib(text: str) -> dict:
    entries = {}
    for m in re.finditer(r"@(\w+)\s*\{\s*([^,\s]+)\s*,", text):
        start = m.end()
        end = match_close(text, text.index("{", m.start()))
        body = text[start:end]
        fields = {}
        for fm in re.finditer(r"(\w+)\s*=\s*", body):
            k = fm.group(1).lower()
            p = fm.end()
            if body[p] == "{":
                q = match_close(body, p)
                v = body[p + 1:q]
            elif body[p] == '"':
                q = body.index('"', p + 1)
                v = body[p + 1:q]
            else:
                v = re.match(r"[^,\n]+", body[p:]).group(0)
            if k not in fields:
                fields[k] = " ".join(v.split())
        entries[m.group(2)] = {"type": m.group(1).lower(), **fields}
    return entries


def mdpi_author(a: str) -> str:
    a = delatex(a.strip())
    if "," in a:
        last, first = [x.strip() for x in a.split(",", 1)]
    else:
        parts = a.split()
        last, first = parts[-1], " ".join(parts[:-1])
    inits = "".join(f"{p[0]}." if not p.endswith(".") else p for p in re.split(r"[\s]+", first) if p)
    inits = re.sub(r"(\w)-(\w)", r"\1.-\2", inits)
    return f"{last}, {inits}" if inits else last


def format_ref(e: dict) -> str:
    authors = [mdpi_author(a) for a in re.split(r"\s+and\s+", e.get("author", "")) if a.strip()]
    if authors and authors[-1].lower().startswith("others"):
        authors = authors[:-1] + ["et al."]
    au = "; ".join(authors)
    t = html.escape(delatex(e.get("title", "")))
    y = e.get("year", "")
    doi = e.get("doi")
    tail = f" https://doi.org/{html.escape(doi)}." if doi else ""
    if e["type"] == "article":
        vol = e.get("volume", "")
        num = f" ({e['number']})" if False else ""
        pages = delatex(e.get("pages", ""))
        jr = html.escape(delatex(e.get("journal", "")))
        s = f"{au} {t}. <i>{jr}</i> <b>{y}</b>"
        if vol:
            s += f", <i>{vol}</i>{num}"
        if pages:
            s += f", {pages}"
        return s + "." + tail
    if e["type"] in ("inproceedings", "incollection"):
        bt = html.escape(delatex(e.get("booktitle", "")))
        pages = delatex(e.get("pages", ""))
        s = f"{au} {t}. In <i>{bt}</i>"
        if e.get("address"):
            s += f", {delatex(e['address'])}"
        s += f", {y}"
        if pages:
            s += f"; pp. {pages}"
        return s + "." + tail
    if e["type"] == "book":
        pub = delatex(e.get("publisher", ""))
        return f"{au} <i>{t}</i>; {pub}, {y}." + tail
    pub = delatex(e.get("publisher", e.get("institution", e.get("howpublished", ""))))
    url = e.get("url")
    s = f"{au} {t}. {pub + ', ' if pub else ''}{y}."
    if url:
        s += f" Available online: {html.escape(url)}."
    return s + tail


# ----------------------------------------------------------------- converter


def hfield_raw(header: str, name: str) -> str:
    m = re.search(name + r":\s*\[", header)
    k = m.end() - 1
    return header[k + 1:match_close(header, k)]


class Conv:
    def __init__(self, src: str, bib: dict, base: Path):
        self.src, self.bib, self.base = src, bib, base
        self.cites: list[str] = []
        self.labels: dict[str, str] = {}
        self.out: list[str] = []

    # -- first pass: numbers for headings, figures, tables, citations
    def number(self, body: str):
        h = [0, 0, 0]
        nfig = ntab = 0
        numbering = True
        i = 0
        lines = body.split("\n")
        for ln in lines:
            if ln.startswith("#set heading(numbering: none)"):
                numbering = False
            m = re.match(r"^(=+)\s+(.*?)(?:\s*<([\w:\-]+)>)?\s*$", ln)
            if m and numbering:
                lvl = len(m.group(1)) - 1
                h[lvl] += 1
                for k in range(lvl + 1, 3):
                    h[k] = 0
                if m.group(3):
                    self.labels[m.group(3)] = ".".join(str(x) for x in h[:lvl + 1])
        for m in re.finditer(r"#figure\(", body):
            j = match_close(body, m.end() - 1)
            inner = body[m.end():j]
            lab = re.match(r"\s*<([\w:\-]+)>", body[j + 1:])
            is_tab = re.search(r"^\s*table\(", inner, re.M) is not None and "image(" not in inner
            if is_tab:
                ntab += 1; num = f"Table {ntab}"
            else:
                nfig += 1; num = f"Figure {nfig}"
            if lab:
                self.labels[lab.group(1)] = num
        for m in re.finditer(r"(?<![\w\\])@([A-Za-z0-9_\-]+(?::[A-Za-z0-9_\-]+)?)", body):
            k = m.group(1).rstrip(":.")
            if k in self.bib and k not in self.cites:
                self.cites.append(k)

    # -- inline content
    def math(self, m: str) -> str:
        m = m.strip()
        m = re.sub(r'"([^"]+)"', lambda x: "\x01" + x.group(1) + "\x02", m)
        m = m.replace("\\/", "/")
        m = re.sub(r"bold\((\w)\)", r"<b>\1</b>", m)
        m = re.sub(r"\^\(([^)]*)\)", lambda x: f"<sup>{x.group(1)}</sup>", m)
        m = re.sub(r"\^(\w+)", r"<sup>\1</sup>", m)
        m = re.sub(r"_\(([^)]*)\)", r"<sub>\1</sub>", m)
        m = re.sub(r"_(\w+)", r"<sub>\1</sub>", m)
        m = re.sub(r"(?<![<\w/])([A-Za-z])(?![\w>])", r"<i>\1</i>", m)   # single-letter variables
        m = m.replace(" - ", " − ").replace("(-", "(−").replace("<sup>-", "<sup>−")
        if m.startswith("-"):
            m = "−" + m[1:]
        m = m.replace("\x01", "").replace("\x02", "").replace("'", "′")
        return m

    def cite_group(self, keys: list[str]) -> str:
        nums = sorted(self.cites.index(k) + 1 for k in keys)
        parts, i = [], 0
        while i < len(nums):
            j = i
            while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
                j += 1
            parts.append(f"{nums[i]}–{nums[j]}" if j - i >= 2 else ",".join(str(n) for n in nums[i:j + 1]))
            i = j + 1
        return "[" + ",".join(parts) + "]"

    def inline(self, s: str) -> str:
        out, i = [], 0
        bold = ital = False
        while i < len(s):
            c = s[i]
            if c == "\\" and i + 1 < len(s):
                nx = s[i + 1]
                if nx in "\n":
                    out.append("<br>"); i += 2; continue
                if nx == " " or i + 1 == len(s):
                    out.append("<br>"); i += 2; continue
                out.append(html.escape(nx)); i += 2; continue
            if s.startswith("#sub[", i) or s.startswith("#super[", i):
                tag = "sub" if s.startswith("#sub[", i) else "sup"
                k = s.index("[", i); j = match_close(s, k)
                out.append(f"<{tag}>{self.inline(s[k + 1:j])}</{tag}>"); i = j + 1; continue
            if s.startswith("#link(", i):
                k = s.index("(", i); j = match_close(s, k)
                url = s[k + 1:j].strip().strip('"')
                out.append(f'<a href="{html.escape(url)}">{html.escape(url)}</a>'); i = j + 1; continue
            if s.startswith("#h(", i) or s.startswith("#v(", i):
                k = s.index("(", i); i = match_close(s, k) + 1; continue
            if c == "$":
                j = s.index("$", i + 1)
                out.append(self.math(s[i + 1:j])); i = j + 1; continue
            if c == "@" and (i == 0 or not (s[i - 1].isalnum())):
                m = re.match(r"@([A-Za-z0-9_\-]+(?::[A-Za-z0-9_\-]+)?)", s[i:])
                if m:
                    key = m.group(1)
                    trail = ""
                    while key and key[-1] in ":.":
                        trail = key[-1] + trail; key = key[:-1]
                    if key in self.bib:
                        keys = [key]; j = i + len("@" + key)
                        while True:     # merge "@a @b" into one group
                            m2 = re.match(r"\s+@([A-Za-z0-9_\-]+)", s[j:])
                            if m2 and m2.group(1).rstrip(":.") in self.bib and not trail:
                                keys.append(m2.group(1).rstrip(":.")); j += m2.end()
                            else:
                                break
                        out.append(self.cite_group(keys) + trail); i = j + len(trail) if False else j + len(trail); continue
                    if key in self.labels:
                        lab = self.labels[key]
                        if key.startswith("sec:"):
                            lab = f"Section {lab}"
                        out.append(lab + trail); i += 1 + len(key) + len(trail); continue
            if c == "_" and (ital or (i + 1 < len(s) and not s[i + 1].isspace())):
                ital = not ital; out.append("<i>" if ital else "</i>"); i += 1; continue
            if c == "*" and (bold or (i + 1 < len(s) and not s[i + 1].isspace())):
                bold = not bold; out.append("<b>" if bold else "</b>"); i += 1; continue
            if s.startswith("---", i):
                out.append("—"); i += 3; continue
            if s.startswith("--", i):
                out.append("–"); i += 2; continue
            if c == "~":
                out.append("&nbsp;"); i += 1; continue
            if c == '"':
                # typographic quotes
                prev = s[i - 1] if i else " "
                out.append("“" if prev.isspace() or prev in "([" else "”"); i += 1; continue
            out.append(html.escape(c)); i += 1
        if ital: out.append("</i>")
        if bold: out.append("</b>")
        return "".join(out)

    # -- blocks
    def table_html(self, inner: str, caption: str | None, label_num: str | None, abbrev=False) -> str:
        args = split_args(inner)
        ncol = 1
        cells = []
        for a in args:
            if a.startswith("columns:"):
                v = a.split(":", 1)[1].strip()
                ncol = int(v) if v.isdigit() else len(split_args(v[1:-1]))
            elif re.match(r"^(align|stroke|inset|fill|gutter|column-gutter|row-gutter):", a):
                continue
            elif a.startswith("table.header("):
                k = a.index("("); j = match_close(a, k)
                for b in split_args(a[k + 1:j]):
                    cells.append(self.cell(b, header=True))
            else:
                cells.append(self.cell(a))
        rows, cur, w = [], [], 0
        for c in cells:
            cur.append(c); w += c[1]
            if w >= ncol:
                rows.append(cur); cur, w = [], 0
        if cur:
            rows.append(cur)
        style = "" if abbrev else ' style="border-collapse:collapse;border-top:1.2pt solid black;border-bottom:1.2pt solid black"'
        h = []
        if caption:
            h.append(f'<p class="caption">{label_num}: {caption}</p>')
        h.append(f'<table width="100%"{style}>')
        for r_i, r in enumerate(rows):
            h.append("<tr>")
            first_body = r_i == 1 and not abbrev
            for txt, span, hdr in r:
                bd = "border-bottom:0.8pt solid black;" if (r_i == 0 and not abbrev) else ""
                sp = f' colspan="{span}"' if span > 1 else ""
                h.append(f'<td{sp} style="{bd}padding:2pt 4.5pt;font-size:{8 if not abbrev else 9}pt">{txt}</td>')
            h.append("</tr>")
        h.append("</table>")
        return "\n".join(h)

    def cell(self, a: str, header=False):
        span = 1
        m = re.match(r"table\.cell\((.*?)\)\[", a, re.S)
        if m:
            sm = re.search(r"colspan:\s*(\d+)", m.group(1))
            span = int(sm.group(1)) if sm else 1
            k = a.index("[", m.end() - 1)
            a = a[k:]
        a = a.strip()
        if a.startswith("[") and a.endswith("]"):
            a = a[1:-1]
        return (self.inline(a), span, header)

    def figure(self, inner: str, label: str | None) -> str:
        cap = None
        m = re.search(r"caption:\s*\[", inner)
        if m:
            k = m.end() - 1; j = match_close(inner, k)
            cap = self.inline(" ".join(inner[k + 1:j].split()))
            inner_wo = inner[:m.start()] + inner[j + 1:]
        else:
            inner_wo = inner
        num = self.labels.get(label, "Figure")
        im = re.search(r'image\("([^"]+)"', inner_wo)
        if im:
            p = (self.base / im.group(1)).resolve()
            return (f'<p class="figure"><img src="{p.as_uri()}" width="499"></p>\n'
                    f'<p class="caption">{num}: {cap or ""}</p>')
        tm = re.search(r"table\(", inner_wo)
        k = tm.end() - 1; j = match_close(inner_wo, k)
        return self.table_html(inner_wo[k + 1:j], cap, num)

    def run(self) -> str:
        src = self.src
        header = src[:src.index("= Introduction")]
        body = src[src.index("= Introduction"):]
        self.number(body)
        # front matter
        def hfield(name):
            m = re.search(name + r":\s*\[", header)
            k = m.end() - 1; j = match_close(header, k)
            return " ".join(header[k + 1:j].split())
        title = self.inline(hfield("title"))
        authors = re.findall(r'name:\s*"([^"]+)"[^)]*?institution:\s*"([^"]+)"[^)]*?mail:\s*"([^"]+)"', header, re.S)
        insts = []
        for _, inst, _ in authors:
            if inst not in insts:
                insts.append(inst)
        corr = re.search(r'mail:\s*"([^"]+)",\s*corresponding:\s*true', header)
        kw = re.findall(r'"([^"]+)"', re.search(r"keywords:\s*\((.*?)\)", header, re.S).group(1))
        o = self.out
        o.append('<p class="article">Article</p>')
        o.append(f"<h1>{title}</h1>")
        o.append('<p class="authors">' + ", ".join(
            f'{html.escape(n)} <sup>{insts.index(i) + 1}{",*" if corr and corr.group(1) == m else ""}</sup>'
            for n, i, m in authors) + "</p>")
        for k, inst in enumerate(insts):
            mails = "; ".join(m for n, i, m in authors if i == inst)
            o.append(f'<p class="affil"><sup>{k + 1}</sup> {html.escape(inst)}; {html.escape(mails)}</p>')
        if corr:
            o.append(f'<p class="affil"><sup>*</sup> Correspondence: {html.escape(corr.group(1))}</p>')
        o.append(f'<p class="abstract"><b>Abstract:</b> {self.inline(" ".join(hfield("abstract").split()))}</p>')
        o.append(f'<p class="abstract keywords"><b>Keywords:</b> {"; ".join(html.escape(k) for k in kw)}.</p>')
        # first-page side bar (citation, dates, licence), placed in a text box by html2docx.ps1
        names = "; ".join(n for n, _, _ in authors)
        doi = re.search(r'doi:\s*"([^"]+)"', header).group(1)
        yr = re.search(r"year:\s*(\d+)", header).group(1)
        mo = re.search(r'month:\s*"([^"]+)"', header).group(1)
        dy = re.search(r"day:\s*(\d+)", header).group(1)
        side = [f"<b>Citation:</b> {html.escape(names)}. {title}. <i>Remote Sens.</i> <b>{yr},</b> {dy}, {mo}. "
                f"https://doi.org/{doi}"]
        chunk: list[str] = []
        prev_br = True
        for ln in hfield_raw(header, "details").split("\n") + [""]:
            st = ln.strip()
            if st.startswith("#v(") or not st:
                if chunk:
                    side.append("<br>".join(chunk)); chunk = []
                prev_br = True
                continue
            br = st.endswith("\\")
            st = st[:-1].strip() if br else st
            if prev_br:
                chunk.append(self.inline(st))
            else:
                chunk[-1] += " " + self.inline(st)
            prev_br = br
        self.sidebar = "".join(f"<p>{x}</p>" for x in side)

        # body
        lines = body.split("\n")
        para: list[str] = []
        numbering = True
        h = [0, 0, 0]

        def flush():
            if para:
                o.append(f"<p>{self.inline(' '.join(x.strip() for x in para))}</p>")
                para.clear()

        text = "\n".join(lines)
        pos = 0
        list_items: list[tuple[str, str]] = []

        def flush_list():
            if list_items:
                tag = "ol" if list_items[0][0] == "+" else "ul"
                o.append(f"<{tag}>" + "".join(f"<li>{self.inline(t)}</li>" for _, t in list_items) + f"</{tag}>")
                list_items.clear()

        while pos < len(text):
            nl = text.find("\n", pos)
            if nl < 0:
                nl = len(text)
            ln = text[pos:nl]
            st = ln.strip()
            if st.startswith("#figure(") or st.startswith("#table("):
                flush(); flush_list()
                k = text.index("(", pos); j = match_close(text, k)
                lab = re.match(r"\s*<([\w:\-]+)>", text[j + 1:])
                if st.startswith("#figure("):
                    o.append(self.figure(text[k + 1:j], lab.group(1) if lab else None))
                else:
                    o.append(self.table_html(text[k + 1:j], None, None, abbrev=True))
                pos = j + 1 + (lab.end() if lab else 0)
                continue
            if st.startswith("#text(") and st.endswith("["):
                flush(); flush_list()
                k = text.index("[", pos); j = match_close(text, k)
                text = text[:pos] + text[k + 1:j] + text[j + 1:]   # unwrap
                continue
            if st.startswith("#set heading(numbering: none)"):
                numbering = False
            if st.startswith("#bibliography("):
                flush(); flush_list()
                o.append("<h2>References</h2>")
                o.append("<ol class=\"refs\">" + "".join(
                    f"<li>{format_ref(self.bib[k])}</li>" for k in self.cites) + "</ol>")
                pos = nl + 1
                continue
            if st.startswith(("#set", "#show", "#v(", "//", "#import")) or st == "]":
                flush(); flush_list(); pos = nl + 1; continue
            m = re.match(r"^(=+)\s+(.*?)(?:\s*<([\w:\-]+)>)?\s*$", ln)
            if m:
                flush(); flush_list()
                lvl = len(m.group(1)) - 1
                num = ""
                if numbering:
                    h[lvl] += 1
                    for kk in range(lvl + 1, 3):
                        h[kk] = 0
                    num = ".".join(str(x) for x in h[:lvl + 1]) + ". "
                o.append(f"<h{lvl + 2}>{num}{self.inline(m.group(2))}</h{lvl + 2}>")
                pos = nl + 1; continue
            lm = re.match(r"^([-+])\s+(.*)$", st)
            if lm:
                flush()
                list_items.append((lm.group(1), lm.group(2)))
                pos = nl + 1; continue
            if not st:
                flush(); flush_list(); pos = nl + 1; continue
            if list_items and not para:       # continuation of a list item
                list_items[-1] = (list_items[-1][0], list_items[-1][1] + " " + st)
                pos = nl + 1; continue
            para.append(ln)
            pos = nl + 1
        flush(); flush_list()
        css = """
body { font-family: 'Palatino Linotype', 'Book Antiqua', serif; font-size: 10pt; }
p { margin: 0 0 7pt 0; text-align: justify; line-height: 13.5pt; }
h1 { font-size: 18pt; font-weight: bold; margin: 0 0 4pt 0; line-height: 21pt; }
h2 { font-size: 14pt; font-weight: bold; margin: 14pt 0 8pt 0; }
h3 { font-size: 12pt; font-weight: bold; margin: 12pt 0 8pt 0; }
h4 { font-size: 10pt; font-weight: bold; margin: 10pt 0 6pt 0; }
p.article { font-style: italic; margin: 6pt 0 2pt 0; }
p.authors { font-weight: bold; margin: 0 0 8pt 0; }
p.affil { font-size: 9pt; margin: 0; line-height: 11.5pt; text-align: left; }
p.abstract { font-size: 9pt; margin: 8pt 0 0 0; line-height: 12pt; }
p.keywords { margin: 8pt 0 10pt 0; padding-bottom: 5pt; border-bottom: 0.5pt solid black; }
p.figure { text-align: center; margin: 8pt 0 4pt 0; line-height: normal; }
p.caption { font-size: 8pt; margin: 2pt 37pt 12pt 37pt; line-height: 10pt; }
td { font-size: 8pt; vertical-align: top; }
li { margin-bottom: 4pt; text-align: justify; line-height: 13.5pt; }
ol.refs li { font-size: 9pt; line-height: 11.5pt; }
"""
        return ('<!DOCTYPE html><html><head><meta charset="utf-8"><title>manuscript</title>'
                f"<style>{css}</style></head><body>\n" + "\n".join(o) + "\n</body></html>")


BACK = ("Author Contributions", "Funding", "Institutional Review Board Statement", "Informed Consent Statement",
        "Data Availability Statement", "Acknowledgments", "Conflicts of Interest", "Supplementary Materials")


def mdpi_tokens(doc: str) -> tuple[str, str]:
    """Mark every paragraph of the HTML with a @@kind@@ token for html2mdpi.ps1, which applies the
    styles of the official MDPI Word template. Returns (front part up to the authors, the rest)."""
    body = doc[doc.index("<body>") + 6:doc.index("</body>")]
    body = re.sub(r"font-size:\d+pt;?", "", body)
    body = body.replace('<p class="article">', "<p>@@article@@")
    body = re.sub(r"<h1>(.*?)</h1>", r"<p>@@title@@\1</p>", body, flags=re.S)
    def authors(m):
        t = m.group(1)
        head, sep, last = t.rpartition("</sup>, ")
        return "<p>@@authors@@" + (head + "</sup> and " + last if sep else t) + "</p>"
    body = re.sub(r'<p class="authors">(.*?)</p>', authors, body, flags=re.S)
    body = re.sub(r'<p class="affil"><sup>([^<]+)</sup>\s*', r"<p>@@aff@@\1@@TAB@@", body)
    body = re.sub(r'<p class="abstract"><b>Abstract:</b>\s*', "<p>@@abshead@@<b>Abstract</b></p><p>@@abs@@", body)
    body = re.sub(r'<p class="abstract keywords">(.*?)</p>', r"<p>@@kw@@\1</p><p>@@line@@</p>", body, flags=re.S)
    for h, k in (("h2", "h1"), ("h3", "h2"), ("h4", "h3")):
        body = body.replace(f"<{h}>", f"<{h}>@@{k}@@")
    body = body.replace('<p class="figure">', "<p>@@fig@@")
    body = re.sub(r'<p class="caption">(Figure|Table) ([\w.]+): ', r"<p>@@CAP\1@@<b>\1 \2.</b> ", body)
    body = body.replace("@@CAPFigure@@", "@@fcap@@").replace("@@CAPTable@@", "@@tcap@@")
    def refs(m):
        return "".join(f"<p>@@ref@@{x}</p>" for x in re.findall(r"<li>(.*?)</li>", m.group(1), re.S))
    body = re.sub(r'<ol class="refs">(.*?)</ol>', refs, body, flags=re.S)
    def lst(m):
        tag, kind = m.group(1), ("ol" if m.group(1) == "ol" else "ul")
        items = re.findall(r"<li>(.*?)</li>", m.group(2), re.S)
        return "".join(f"<p>@@{kind}{'1' if i == 0 and kind == 'ol' else ''}@@{x}</p>" for i, x in enumerate(items))
    body = re.sub(r"<(ol|ul)>(.*?)</\1>", lst, body, flags=re.S)
    def plain(m):
        t = m.group(1)
        if re.match(r"<b>(%s)" % "|".join(BACK), t):
            return "<p>@@back@@" + t
        if t.startswith("<b>Abbreviations</b>"):
            return "<p>@@h1@@Abbreviations"
        if t.startswith("The following abbreviations"):
            return "<p>@@pni@@" + t
        return "<p>@@p@@" + t
    body = re.sub(r"<p>(?!@@)(.*?)(?=</p>)", plain, body, flags=re.S)
    body = body.replace("<p>@@h1@@Abbreviations</b>", "<p>@@h1@@Abbreviations")
    k = body.index("@@aff@@")
    k = body.rindex("<p>", 0, k)
    wrap = lambda b: '<!DOCTYPE html><html><head><meta charset="utf-8"></head><body>' + b + "</body></html>"
    return wrap(body[:k]), wrap(body[k:])


def main():
    src_p, out_p = Path(sys.argv[1]), Path(sys.argv[2])
    src = src_p.read_text(encoding="utf-8")
    bibm = re.search(r'#bibliography\("([^"]+)"', src)
    bib = parse_bib((src_p.parent / bibm.group(1)).read_text(encoding="utf-8"))
    c = Conv(src, bib, src_p.parent)
    doc = c.run()
    out_p.write_text(doc, encoding="utf-8")
    fa, fb = mdpi_tokens(doc)
    out_p.with_name(out_p.stem + "_mdpi_a.html").write_text(fa, encoding="utf-8")
    # plain front matter for the template's own title and author paragraphs
    import json as _json
    ttl = re.search(r"@@title@@(.*?)</p>", fa, re.S).group(1)
    auth = re.search(r"@@authors@@(.*?)</p>", fa, re.S).group(1)
    parts = re.findall(r"(.*?)<sup>(.*?)</sup>", auth, re.S)
    out_p.with_name(out_p.stem + "_mdpi_front.json").write_text(_json.dumps({
        "title": html.unescape(re.sub(r"<[^>]+>", "", ttl)),
        "authors": [[html.unescape(n), m] for n, m in parts]}, ensure_ascii=False), encoding="utf-8")
    out_p.with_name(out_p.stem + "_mdpi_b.html").write_text(fb, encoding="utf-8")
    out_p.with_name(out_p.stem + "_sidebar.html").write_text(
        '<!DOCTYPE html><html><head><meta charset="utf-8"><style>p { font-family: \'Palatino Linotype\'; '
        'font-size: 7pt; line-height: 9pt; margin: 0 0 9pt 0; text-align: left; }</style></head><body>'
        + c.sidebar + "</body></html>", encoding="utf-8")
    missing = sorted(set(re.findall(r"(?<![\w\\])@([a-z][\w]*:[\w\-]+)", src[src.index("= Introduction"):])) - set(c.labels))
    print(f"{len(c.cites)} references, {sum(v.startswith('Figure') for v in c.labels.values())} figures, "
          f"{sum(v.startswith('Table') for v in c.labels.values())} tables; unresolved labels: {missing}")


if __name__ == "__main__":
    main()
