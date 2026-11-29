#!/usr/bin/env python3
"""
Build PDF versions of the PMD guides with figures.

  1. python3 Guides/make_guide_figures.py      (figures from the measured data)
  2. python3 Guides/build_guide_pdfs.py        (this script)

Converts PMD_guide_telecom.md and PMD_guide_optics.md to styled HTML (figures embedded,
placed at the end of the section they belong to), then prints each page to PDF with
Microsoft Edge in headless mode on the Windows side (WSL). Output: Guides/*.pdf and *.html.
The markdown files are not modified.
"""
import base64
import html
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "figures")
EDGE = "/mnt/c/Program Files (x86)/Microsoft/Edge/Application/msedge.exe"

# heading prefix -> figures placed at the end of that section: (file, caption)
F = {
    "dgd": ("dgd_vs_length.png", "DGD against EDF length. Sagnac (sine fit, 1610–1685 nm), FA L-band with the "
            "published K = 0.82 and recomputed with K = 1 (error bars: std over 100 polarization states), and FA "
            "O-band. All grow linearly with length; the dotted line is the linear fit through the Sagnac points."),
    "fa_setup": ("fa_setup.png", "Fixed Analyzer chain as described by the standard (IEC 60793-1-48). The "
                 "motorized 3-paddle controller and 100 random states come from the acquisition script; check "
                 "the exact bench order against the lab notebook."),
    "fa_example": ("fa_example.png", "Left: one FA difference spectrum (30 m, O-band, file 1) with the "
                   "Savitzky–Golay smoothed trace and the extrema found by the Billauer detector. Right: number of "
                   "extrema against detection threshold Δ; the first stable plateau sets Δ."),
    "fa_hist": ("fa_hist.png", "FA DGD over 100 random input polarization states per fiber and band (K = 0.82). "
                "Numbers: band means in ps."),
    "sagnac_setup": ("sagnac_setup.png", "Sagnac loop with an in-loop polarizer. The source enters at A; the "
                     "two counter-propagating beams recombine in the coupler and the OSA records port B."),
    "step0": ("step0_setup.png", "Step 0 reference: loop open, the OSA records port C, then port D."),
    "kappa": ("step0_kappa.png", "Step 0 result (3 sweeps per port, 18.11.2026). Left: port levels and their sum, "
              "the reference R. Right: coupler split ratio κ(λ), drifting from 52:48 to about 40:60."),
    "sagnac_30m": ("sagnac_30m.png", "30 m EDF, sweep 1. Top: loop output and step 0 reference; above about "
                   "1685 nm the loop output reaches the OSA noise floor. Bottom: normalized and detrended "
                   "transmission in the analysis window with the sine fit."),
    "sagnac_all": ("sagnac_all.png", "Normalized transmission (sweep 1) and sine fit for all three lengths, "
                   "1610–1685 nm. The 20 m fiber has irregular fringe spacing and two unusually deep minima."),
    "theory": ("sagnac_theory.png", "Transmission model of the loop for three axis angles θ: the angle changes "
               "the fringe height only; the fringe positions, and therefore the DGD, stay the same."),
    "references": ("references.png", "Reference candidates. Two loops with a short fiber instead of the EDF differ "
                   "by about 9 dB, depending on how the cords lie; step 0 (loop open) does not depend on that."),
    "resolution": ("resolution.png", "Day-1 test, 30 m EDF: at 0.2 nm resolution the weak end falls below the "
                   "OSA's sensitivity (−210 dBm readings, marked ×); at 1.0 nm it stays measurable."),
    "pcd": ("pcd.png", "Left: PCD (dΔτ/dω) from the chirped sine fit on the measured spectra, in two windows; "
            "sign and size are not consistent between fibers or windows. Right: the same fit on synthetic spectra "
            "with known slope (tick) recovers it to within 1 %."),
    "cascade": ("cascade.png", "Model: accumulated DGD from the EDF in a chain of amplifiers with randomly "
                "oriented axes (√N growth), using the measured per-piece DGD. Dashed: rule-of-thumb limits."),
}
PLACEMENT = {
    "PMD_guide_telecom.md": {
        "1. Results at a glance": ["dgd"], "4.2 Setup": ["fa_setup"], "4.5": ["fa_example"],
        "4.6": ["fa_hist"], "5.2": ["sagnac_setup", "step0", "kappa"], "5.4": ["sagnac_30m"],
        "5.5": ["sagnac_all"], "7.": ["pcd"], "8.": ["cascade"], "9.": ["resolution", "references"],
    },
    "PMD_guide_optics.md": {
        "1. Summary": ["dgd"], "3.2": ["fa_setup", "fa_example"], "3.3": ["fa_hist"],
        "4.1": ["sagnac_setup"], "4.2": ["theory"], "4.3": ["references", "step0", "kappa"],
        "4.4": ["resolution"], "4.5": ["sagnac_30m"], "4.6": ["sagnac_all"], "7.1": ["pcd"],
    },
}

CSS = """
@page { size: A4; margin: 17mm 16mm 18mm 16mm;
        @bottom-center { content: counter(page); font: 8pt 'Segoe UI', sans-serif; color: #8a8984; } }
* { box-sizing: border-box; }
body { font: 9.6pt/1.5 'Segoe UI', 'DejaVu Sans', sans-serif; color: #1b1b1a; margin: 0; }
h1 { font-size: 21pt; line-height: 1.2; margin: 0 0 4pt; color: #0b0b0b; }
.subtitle { font-size: 11pt; color: #52514e; margin: 0 0 14pt; }
h2 { font-size: 14pt; margin: 20pt 0 6pt; padding-top: 4pt; border-top: 1.5pt solid #2a78d6; color: #0b0b0b;
     break-after: avoid; }
h3 { font-size: 11.2pt; margin: 14pt 0 4pt; color: #0b0b0b; break-after: avoid; }
h4 { font-size: 10pt; margin: 10pt 0 3pt; break-after: avoid; }
p { margin: 0 0 6pt; }
ul, ol { margin: 0 0 6pt; padding-left: 16pt; }
li { margin: 1.5pt 0; }
li > p { margin: 0 0 3pt; }
code { font: 8.6pt Consolas, 'DejaVu Sans Mono', monospace; background: #f3f2ee; padding: 0 2pt; border-radius: 2pt; }
pre { font: 8.4pt/1.4 Consolas, 'DejaVu Sans Mono', monospace; background: #f6f5f2; border-left: 2.5pt solid #2a78d6;
      padding: 5pt 8pt; margin: 4pt 0 8pt; white-space: pre-wrap; break-inside: avoid; }
pre code { background: none; padding: 0; }
blockquote { margin: 6pt 0 8pt; padding: 5pt 9pt; background: #fdf3e0; border-left: 2.5pt solid #eda100;
             break-inside: avoid; }
blockquote p { margin: 0; }
table { border-collapse: collapse; width: 100%; margin: 4pt 0 9pt; font-size: 8.6pt; break-inside: avoid; }
th { text-align: left; background: #eef3fb; color: #0b0b0b; font-weight: 600; }
th, td { border-bottom: 0.6pt solid #dcdbd6; padding: 3pt 5pt; vertical-align: top; }
hr { border: none; margin: 0; }
figure { margin: 8pt 0 12pt; break-inside: avoid; }
figure img { width: 100%; display: block; }
figcaption { font-size: 8.3pt; color: #52514e; margin-top: 3pt; line-height: 1.4; }
figcaption b { color: #0b0b0b; }
strong { color: #0b0b0b; }
"""


def inline(text):
    t = html.escape(text, quote=False)
    parts = re.split(r"(`[^`]+`)", t)
    out = []
    for p in parts:
        if p.startswith("`") and p.endswith("`") and len(p) > 1:
            out.append("<code>{}</code>".format(p[1:-1]))
            continue
        p = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", p)
        p = re.sub(r"(?<![\w*])\*(?!\s)(.+?)(?<![\s*])\*(?![\w*])", r"<em>\1</em>", p)
        out.append(p)
    return "".join(out)


LIST_RE = re.compile(r"^(\s*)([-*]|\d+\.)\s+(.*)$")


def indent_of(s):
    return len(s) - len(s.lstrip(" "))


def is_block_start(line):
    s = line.strip()
    return (s.startswith("#") or s.startswith("```") or s.startswith(">") or s.startswith("|")
            or s == "---" or bool(LIST_RE.match(line)) and indent_of(line) == 0)


def parse(lines, tight=False):
    out, i = [], 0
    while i < len(lines):
        line = lines[i]
        if not line.strip():
            i += 1
            continue
        s = line.strip()
        if s.startswith("```"):
            j = i + 1
            while j < len(lines) and not lines[j].strip().startswith("```"):
                j += 1
            out.append("<pre><code>{}</code></pre>".format(html.escape("\n".join(lines[i + 1:j]))))
            i = j + 1
        elif indent_of(line) >= 4:
            j, block = i, []
            while j < len(lines) and (not lines[j].strip() or indent_of(lines[j]) >= 4):
                block.append(lines[j][4:] if lines[j].strip() else "")
                j += 1
            while block and not block[-1]:
                block.pop()
            out.append("<pre><code>{}</code></pre>".format(html.escape("\n".join(block))))
            i = j
        elif s.startswith("#"):
            level = len(s) - len(s.lstrip("#"))
            out.append(("H", level, s[level:].strip()))
            i += 1
        elif s == "---":
            out.append("<hr>")
            i += 1
        elif s.startswith(">"):
            j, block = i, []
            while j < len(lines) and lines[j].strip().startswith(">"):
                block.append(lines[j].strip()[1:].lstrip())
                j += 1
            out.append("<blockquote>{}</blockquote>".format(render(parse(block))))
            i = j
        elif s.startswith("|"):
            j, rows = i, []
            while j < len(lines) and lines[j].strip().startswith("|"):
                rows.append([c.strip() for c in lines[j].strip().strip("|").split("|")])
                j += 1
            head, body = rows[0], [r for r in rows[2:]]
            t = "<table><thead><tr>{}</tr></thead><tbody>{}</tbody></table>".format(
                "".join("<th>{}</th>".format(inline(c)) for c in head),
                "".join("<tr>{}</tr>".format("".join("<td>{}</td>".format(inline(c)) for c in r)) for r in body))
            out.append(t)
            i = j
        elif LIST_RE.match(line):
            m = LIST_RE.match(line)
            base = indent_of(line)
            ordered = m.group(2)[0].isdigit()
            items, j = [], i
            while j < len(lines):
                m = LIST_RE.match(lines[j])
                if not (m and indent_of(lines[j]) == base and m.group(2)[0].isdigit() == ordered):
                    break
                cont = len(m.group(1)) + len(m.group(2)) + 1
                content = [m.group(3)]
                j += 1
                while j < len(lines):
                    if not lines[j].strip():
                        k = j
                        while k < len(lines) and not lines[k].strip():
                            k += 1
                        if k < len(lines) and indent_of(lines[k]) > base:
                            content.extend([""] * (k - j))
                            j = k
                            continue
                        break
                    if indent_of(lines[j]) <= base:
                        break
                    content.append(lines[j][min(cont, indent_of(lines[j])):])
                    j += 1
                items.append(content)
            tag = "ol" if ordered else "ul"
            out.append("<{}>{}</{}>".format(tag, "".join(
                "<li>{}</li>".format(render(parse(c, tight=True))) for c in items), tag))
            i = j
        else:
            j, para = i, []
            while j < len(lines) and lines[j].strip() and not (j > i and is_block_start(lines[j])) \
                    and not (j > i and LIST_RE.match(lines[j])):
                para.append(lines[j].strip())
                j += 1
            out.append(("P", " ".join(para)))
            i = j
    if tight and out and isinstance(out[0], tuple) and out[0][0] == "P":
        out[0] = ("PT", out[0][1])
    return out


def render(blocks):
    res = []
    for b in blocks:
        if isinstance(b, tuple):
            if b[0] == "P":
                res.append("<p>{}</p>".format(inline(b[1])))
            elif b[0] == "PT":
                res.append(inline(b[1]))
            elif b[0] == "H":
                res.append("<h{0}>{1}</h{0}>".format(b[1], inline(b[2])))
        else:
            res.append(b)
    return "\n".join(res)


def figure_html(key, n):
    fname, cap = F[key]
    with open(os.path.join(FIG, fname), "rb") as fh:
        data = base64.b64encode(fh.read()).decode()
    return ('<figure><img src="data:image/png;base64,{}" alt="{}"><figcaption><b>Figure {}.</b> {}</figcaption>'
            '</figure>').format(data, html.escape(cap), n, inline(cap))


def build_html(md_name):
    with open(os.path.join(HERE, md_name), encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    blocks = parse(lines)
    placement = PLACEMENT[md_name]
    out, pending, pend_level, fig_n, title_done = [], [], 0, 0, False
    for b in blocks:
        if isinstance(b, tuple) and b[0] == "H" and (not pending or b[1] <= pend_level):
            for key in pending:
                fig_n += 1
                out.append(figure_html(key, fig_n))
            pending = []
        if isinstance(b, tuple) and b[0] == "H":
            if b[1] == 1 and not title_done:
                out.append("<h1>{}</h1>".format(inline(b[2])))
                title_done = True
                continue
            for prefix, keys in placement.items():
                if b[2].startswith(prefix):
                    pending, pend_level = list(keys), b[1]
        if isinstance(b, tuple) and b[0] == "P" and title_done and len(out) == 1:
            out.append('<p class="subtitle">{}</p>'.format(inline(b[1])))
            continue
        out.append(render([b]))
    for key in pending:
        fig_n += 1
        out.append(figure_html(key, fig_n))
    title = re.sub(r"<[^>]+>", "", out[0])
    return ('<!doctype html><html><head><meta charset="utf-8"><title>{}</title><style>{}</style></head>'
            '<body>{}</body></html>').format(html.escape(title), CSS, "\n".join(out)), fig_n


def win_temp():
    r = subprocess.run(["cmd.exe", "/c", "echo %TEMP%"], capture_output=True, text=True, cwd="/mnt/c")
    wt = r.stdout.strip()
    lt = subprocess.run(["wslpath", "-u", wt], capture_output=True, text=True).stdout.strip()
    return wt, lt


def main():
    if not os.path.exists(EDGE):
        sys.exit("Microsoft Edge not found at " + EDGE)
    wt, lt = win_temp()
    work_l = os.path.join(lt, "pmd_guides_pdf")
    work_w = wt + "\\pmd_guides_pdf"
    os.makedirs(work_l, exist_ok=True)
    for md in ("PMD_guide_telecom.md", "PMD_guide_optics.md"):
        base = md[:-3]
        page, n = build_html(md)
        with open(os.path.join(HERE, base + ".html"), "w", encoding="utf-8") as fh:
            fh.write(page)
        shutil.copy(os.path.join(HERE, base + ".html"), os.path.join(work_l, base + ".html"))
        pdf_w = work_w + "\\" + base + ".pdf"
        url = "file:///" + (work_w + "\\" + base + ".html").replace("\\", "/")
        subprocess.run([EDGE, "--headless", "--disable-gpu", "--no-pdf-header-footer",
                        "--user-data-dir=" + work_w + "\\profile", "--print-to-pdf=" + pdf_w, url],
                       capture_output=True, timeout=180, cwd="/mnt/c")
        pdf_l = os.path.join(work_l, base + ".pdf")
        if not os.path.exists(pdf_l):
            sys.exit("Edge did not write " + pdf_w)
        shutil.copy(pdf_l, os.path.join(HERE, base + ".pdf"))
        print("{}: {} figures -> Guides/{}.pdf ({:.0f} kB)".format(md, n, base,
                                                                  os.path.getsize(pdf_l) / 1024))
    shutil.rmtree(work_l, ignore_errors=True)


if __name__ == "__main__":
    main()
