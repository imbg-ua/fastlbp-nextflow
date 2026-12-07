#!/usr/bin/env python3
"""
Shared look of the pipeline HTML reports and figures.

* ``CSS`` / ``JS``: self-contained styles (light + dark theme, sticky navigation, cards, stat
  tiles, sortable/filterable tables, figure galleries, lightbox) - no CDN needed.
* ``svg_hbar``: small accessible horizontal bar charts (hover titles, value at the tip) that
  are always paired with a table view in the reports.
* ``apply_mpl_style``: matplotlib defaults matching the report (recessive axes, system sans).
* helpers to embed files (``img_tag``, ``df_table``).

Colours follow a validated colour-blind-safe categorical order (blue, orange, aqua, yellow,
magenta, green, violet, red), a single-hue blue sequential ramp and a blue<->red diverging pair
with a neutral grey midpoint.
"""

from __future__ import annotations

import base64
import html
import io
import mimetypes
import os

import numpy as np
import pandas as pd

CATEGORICAL = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#ec4647']
CATEGORICAL_DARK = ['#338ced', '#e76624', '#00a888', '#d28e05', '#e24d8b', '#0aac23', '#9887ef', '#eb6263']
SEQUENTIAL = ['#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e']
DIVERGING = ('#257de0', '#efefef', '#ec4647')  # low, mid, high
INK, INK_2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
STATUS = {'good': '#0aac23', 'warning': '#fbb315', 'serious': '#f18a59', 'critical': '#dc3c3d'}


# --- matplotlib --- #

def apply_mpl_style():
    import matplotlib as mpl
    from cycler import cycler
    mpl.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Inter', 'Segoe UI', 'Helvetica Neue', 'Arial', 'DejaVu Sans'],
        'font.size': 9, 'axes.titlesize': 10, 'axes.titleweight': 'semibold', 'axes.labelsize': 9,
        'axes.edgecolor': AXIS, 'axes.labelcolor': INK_2, 'axes.titlecolor': INK, 'text.color': INK,
        'xtick.color': INK_2, 'ytick.color': INK_2, 'axes.spines.top': False, 'axes.spines.right': False,
        'axes.grid': False, 'grid.color': GRID, 'grid.linewidth': 0.8, 'axes.prop_cycle': cycler(color=CATEGORICAL),
        'lines.linewidth': 2, 'figure.facecolor': 'white', 'savefig.facecolor': 'white', 'legend.frameon': False,
        'image.cmap': 'viridis',
    })


def sequential_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list('report_seq', ['#f5f9ff'] + SEQUENTIAL)


def sequential_cmap_2():
    """Second sequential context (orange, the next categorical hue), e.g. a reference stain."""
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list('report_seq2', ['#fff5ee', '#fbc8a6', '#f8a070', '#f47230', '#c4521a', '#8a3200'])


def diverging_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list('report_div', [DIVERGING[0], DIVERGING[1], DIVERGING[2]])


def categorical_cmap(n: int):
    """Fixed-order categorical colours; past 8 classes falls back to tab20 (legend required)."""
    from matplotlib.colors import ListedColormap
    if n <= len(CATEGORICAL):
        return ListedColormap(CATEGORICAL[:max(n, 1)])
    import matplotlib
    return matplotlib.colormaps['tab20'].resampled(n)


# --- embedding --- #

def file_to_data_uri(path: str, max_width: int = 1600, quality: int = 85) -> str:
    """Embed a file; raster images are downscaled to ``max_width`` and re-encoded as WebP (much smaller)."""
    mime = mimetypes.guess_type(path)[0] or 'application/octet-stream'
    if mime in ('image/png', 'image/jpeg', 'image/tiff'):
        try:
            from PIL import Image
            im = Image.open(path)
            im = im.convert('RGBA' if im.mode in ('RGBA', 'LA', 'P') else 'RGB')
            if im.width > max_width:
                im = im.resize((max_width, round(im.height * max_width / im.width)), Image.Resampling.LANCZOS)
            buf = io.BytesIO()
            im.save(buf, format='WEBP', quality=quality, method=4)
            return 'data:image/webp;base64,' + base64.b64encode(buf.getvalue()).decode()
        except Exception:  # fall back to the raw bytes
            pass
    with open(path, 'rb') as f:
        return f'data:{mime};base64,' + base64.b64encode(f.read()).decode()


def fig_to_data_uri(fig, dpi=110, quality: int = 88) -> str:
    import matplotlib.pyplot as plt
    from PIL import Image
    buf = io.BytesIO()
    fig.savefig(buf, format='png', dpi=dpi, bbox_inches='tight')
    plt.close(fig)
    out = io.BytesIO()
    Image.open(io.BytesIO(buf.getvalue())).convert('RGB').save(out, format='WEBP', quality=quality, method=4)
    return 'data:image/webp;base64,' + base64.b64encode(out.getvalue()).decode()


def img_tag(src: str, caption: str = '', alt: str = '', cls: str = '') -> str:
    """``<figure>`` with an embedded image (path or data URI); click opens the lightbox."""
    if src and not src.startswith('data:'):
        if not os.path.exists(src):
            return ''
        src = file_to_data_uri(src)
    cap = f'<figcaption>{caption}</figcaption>' if caption else ''
    return (f'<figure class="fig {cls}"><img loading="lazy" src="{src}" alt="{html.escape(alt or caption)}" '
            f'onclick="lightbox(this)">{cap}</figure>')


def fmt(v, digits=3):
    if v is None:
        return '–'
    if isinstance(v, float):
        if v != v:  # nan
            return '–'
        if abs(v) >= 1e4 or (0 < abs(v) < 1e-3):
            return f'{v:.2e}'
        return f'{v:.{digits}f}'
    return html.escape(str(v))


def df_table(df, max_rows: int = 200, digits: int = 3, table_id: str = '', caption: str = '',
             searchable: bool | None = None) -> str:
    """Sortable (click headers) and optionally filterable HTML table."""
    if df is None or len(df) == 0:
        return '<p class="muted">No rows.</p>'
    n = len(df)
    df = df.head(max_rows).copy()
    for c in df.columns:  # integer columns that became float because of missing values
        if df[c].dtype.kind == 'f':
            vals = df[c].dropna()
            if len(vals) and (vals == vals.round()).all() and (vals.abs().max() > 1 or (vals == 0).all()):
                df[c] = df[c].astype('Int64')
    searchable = n > 15 if searchable is None else searchable
    tid = table_id or f't{abs(hash(tuple(df.columns))) % 10 ** 8}'
    head = ''.join(f'<th>{html.escape(str(c))}</th>' for c in df.columns)
    rows = []
    for rec in df.itertuples(index=False):
        cells = []
        for v in rec:
            if v is pd.NA:
                v = None
            num = isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, bool)
            cls = 'num' if num else ('wrap' if isinstance(v, str) and len(v) > 60 else '')
            cells.append(f'<td class="{cls}" data-v="{v if num else ""}">{fmt(v, digits)}</td>')
        rows.append('<tr>' + ''.join(cells) + '</tr>')
    search = (f'<input class="tsearch" placeholder="Filter {n} rows…" oninput="filterTable(this, \'{tid}\')">'
              if searchable else '')
    more = f'<p class="muted small">Showing {len(df)} of {n} rows (full table in the results folder).</p>' if n > max_rows else ''
    cap = f'<caption>{html.escape(caption)}</caption>' if caption else ''
    return (f'{search}<div class="tablewrap"><table class="sortable" id="{tid}">{cap}<thead><tr>{head}</tr></thead>'
            f'<tbody>{"".join(rows)}</tbody></table></div>{more}')


# --- SVG charts --- #

def svg_hbar(labels, values, title: str = '', unit: str = '', vmin: float | None = None, vmax: float | None = None,
             color: str = 'var(--series-1)', neg_color: str = 'var(--series-8)', width: int = 560,
             max_bars: int = 30, digits: int = 2, label_width: int = 190) -> str:
    """Horizontal bars from a single baseline (zero), value at the bar tip, hover title per bar."""
    labels, values = list(labels)[:max_bars], [float(v) for v in list(values)[:max_bars]]
    if not values:
        return ''
    bar, gap = 14, 8
    lo = min(0.0, min(values)) if vmin is None else vmin
    hi = max(0.0, max(values)) if vmax is None else vmax
    hi = hi if hi > lo else lo + 1
    pad = 48 if lo < 0 else 0  # room for value labels left of negative bars
    plot_w = width - label_width - 56 - pad
    x = lambda v: label_width + pad + (v - lo) / (hi - lo) * plot_w  # noqa: E731
    h = len(values) * (bar + gap) + 28
    out = [f'<svg class="hbar" viewBox="0 0 {width} {h}" width="{width}" style="max-width:100%;height:auto" '
           f'role="img" aria-label="{html.escape(title)}">']
    x0 = x(0)
    out.append(f'<line x1="{x0:.1f}" x2="{x0:.1f}" y1="0" y2="{h - 22}" class="axis"/>')
    for k, (lab, v) in enumerate(zip(labels, values)):
        y = k * (bar + gap) + 4
        xa, xb = sorted((x0, x(max(lo, min(hi, v)))))
        w = max(xb - xa, 1.0)
        c = color if v >= 0 else neg_color
        r = min(4, w / 2)
        # rounded data end, square at the baseline
        if v >= 0:
            path = (f'M{xa:.1f},{y} h{w - r:.1f} a{r},{r} 0 0 1 {r},{r} v{bar - 2 * r} '
                    f'a{r},{r} 0 0 1 -{r},{r} h-{w - r:.1f} z')
        else:
            path = (f'M{xb:.1f},{y} h-{w - r:.1f} a{r},{r} 0 0 0 -{r},{r} v{bar - 2 * r} '
                    f'a{r},{r} 0 0 0 {r},{r} h{w - r:.1f} z')
        lab_s = html.escape(str(lab))
        short = lab_s if len(lab_s) <= 30 else lab_s[:28] + '…'
        out.append(f'<g class="bar"><title>{lab_s}: {v:.{digits}f}{unit}</title>'
                   f'<rect x="0" y="{y - gap / 2}" width="{width}" height="{bar + gap}" class="hit"/>'
                   f'<text x="{label_width - 8}" y="{y + bar - 3}" class="lab" text-anchor="end">{short}</text>'
                   f'<path d="{path}" fill="{c}"/>'
                   f'<text x="{(xb + 4) if v >= 0 else (xa - 4):.1f}" y="{y + bar - 3}" class="val" '
                   f'text-anchor="{"start" if v >= 0 else "end"}">{v:.{digits}f}{unit}</text></g>')
    for t in _ticks(lo, hi):
        out.append(f'<text x="{x(t):.1f}" y="{h - 6}" class="tick" text-anchor="middle">{t:g}</text>')
    out.append('</svg>')
    cap = f'<div class="charttitle">{html.escape(title)}</div>' if title else ''
    return f'<div class="chart">{cap}{"".join(out)}</div>'


def _ticks(lo, hi, n=5):
    import math
    span = hi - lo
    step = 10 ** math.floor(math.log10(span / n)) if span > 0 else 1
    for m in (1, 2, 2.5, 5, 10):
        if span / (step * m) <= n:
            step *= m
            break
    start = math.ceil(lo / step) * step
    return [round(start + i * step, 10) for i in range(int((hi - start) / step) + 1)]


def stat_tile(label: str, value, note: str = '', status: str | None = None) -> str:
    badge = f'<span class="badge {status}">{ {"good": "✓", "warning": "!", "serious": "!", "critical": "✕"}.get(status, "")} {status}</span>' \
        if status else ''
    return (f'<div class="tile"><div class="tlabel">{html.escape(label)}</div>'
            f'<div class="tvalue">{fmt(value, 2) if isinstance(value, float) else html.escape(str(value))}</div>'
            f'<div class="tnote">{html.escape(note)}{badge}</div></div>')


def r2_status(r2) -> str | None:
    if r2 is None or r2 != r2:
        return None
    return 'good' if r2 >= 0.3 else 'warning' if r2 >= 0.1 else 'critical'


CSS = r"""
:root{color-scheme:light;--page:#f9f9f9;--surface:#ffffff;--surface-2:#f3f4f6;--ink:#191919;--ink-2:#666666;
--grid:#e7e7e7;--axis:#c2c2c2;--border:rgba(11,11,11,.10);--accent:#257de0;--accent-wash:rgba(37,125,224,.08);
--series-1:#257de0;--series-2:#f47230;--series-3:#00b894;--series-8:#ec4647;
--good:#0aac23;--warning:#fbb315;--serious:#f18a59;--critical:#dc3c3d;--good-ink:#006c10;
--shadow:0 1px 2px rgba(0,0,0,.04),0 4px 16px rgba(0,0,0,.04)}
@media (prefers-color-scheme:dark){:root:where(:not([data-theme="light"])){color-scheme:dark;--page:#0b0b0b;--surface:#191919;
--surface-2:#232323;--ink:#efefef;--ink-2:#9c9c9c;--grid:#303030;--axis:#474747;--border:rgba(255,255,255,.10);
--accent:#338ced;--accent-wash:rgba(51,140,237,.12);--series-1:#338ced;--series-2:#e76624;--series-3:#00a888;--series-8:#eb6263;
--good-ink:#53c556;--shadow:none}}
:root[data-theme="dark"]{color-scheme:dark;--page:#0b0b0b;--surface:#191919;--surface-2:#232323;--ink:#efefef;--ink-2:#9c9c9c;
--grid:#303030;--axis:#474747;--border:rgba(255,255,255,.10);--accent:#338ced;--accent-wash:rgba(51,140,237,.12);
--series-1:#338ced;--series-2:#e76624;--series-3:#00a888;--series-8:#eb6263;--good-ink:#53c556;--shadow:none}
*{box-sizing:border-box}
html{scroll-behavior:smooth;scroll-padding-top:16px}
body{margin:0;background:var(--page);color:var(--ink);font:14px/1.55 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}
a{color:var(--accent);text-decoration:none}a:hover{text-decoration:underline}
.layout{display:grid;grid-template-columns:250px minmax(0,1fr);min-height:100vh}
nav.side{position:sticky;top:0;height:100vh;overflow:auto;padding:22px 14px;border-right:1px solid var(--border);background:var(--surface)}
nav.side .brand{font-weight:700;font-size:15px;margin:0 8px 2px}nav.side .sub{color:var(--ink-2);font-size:12px;margin:0 8px 18px}
nav.side a{display:block;padding:6px 10px;border-radius:8px;color:var(--ink-2);font-size:13px}
nav.side a.l2{padding-left:24px;font-size:12px}
nav.side a:hover,nav.side a.active{background:var(--accent-wash);color:var(--ink);text-decoration:none}
nav.side .tools{margin:18px 8px 0;display:flex;gap:6px;flex-wrap:wrap}
button.ghost{border:1px solid var(--border);background:var(--surface);color:var(--ink-2);border-radius:8px;padding:4px 10px;font:inherit;font-size:12px;cursor:pointer}
button.ghost:hover{color:var(--ink);border-color:var(--axis)}
main{padding:28px 36px 80px;max-width:1320px}
header.hero{margin-bottom:22px}header.hero h1{font-size:26px;margin:0 0 4px;letter-spacing:-.01em}
header.hero p{margin:0;color:var(--ink-2)}
.chips{display:flex;flex-wrap:wrap;gap:6px;margin-top:10px}
.chip{background:var(--surface-2);border:1px solid var(--border);color:var(--ink-2);border-radius:999px;padding:2px 10px;font-size:12px}
section{margin:30px 0}section>h2{font-size:19px;margin:0 0 4px;padding-top:6px}
section>.lead{color:var(--ink-2);margin:0 0 14px;max-width:900px}
h3{font-size:15px;margin:18px 0 8px}h4{font-size:13px;margin:14px 0 6px;color:var(--ink-2);text-transform:uppercase;letter-spacing:.04em}
.card{background:var(--surface);border:1px solid var(--border);border-radius:14px;padding:18px 20px;margin:14px 0;box-shadow:var(--shadow)}
.card>h3:first-child{margin-top:0}
details.card>summary{cursor:pointer;list-style:none;font-weight:600;display:flex;align-items:center;gap:10px;flex-wrap:wrap}
details.card>summary::-webkit-details-marker{display:none}
details.card>summary::before{content:"▸";color:var(--ink-2);transition:transform .15s}
details.card[open]>summary::before{transform:rotate(90deg)}
details.card[open]>summary{margin-bottom:12px}
.tiles{display:grid;grid-template-columns:repeat(auto-fill,minmax(170px,1fr));gap:12px;margin:12px 0}
.tile{background:var(--surface);border:1px solid var(--border);border-radius:12px;padding:12px 14px}
.tlabel{color:var(--ink-2);font-size:12px}.tvalue{font-size:24px;font-weight:650;margin-top:2px;letter-spacing:-.01em}
.tnote{color:var(--ink-2);font-size:12px;display:flex;gap:6px;align-items:center;flex-wrap:wrap}
.badge{font-size:11px;border-radius:999px;padding:0 7px;border:1px solid var(--border);color:var(--ink)}
.badge.good{border-color:var(--good)}.badge.warning{border-color:var(--warning)}.badge.critical{border-color:var(--critical)}
.badge.serious{border-color:var(--serious)}
.grid2{display:grid;grid-template-columns:repeat(auto-fit,minmax(420px,1fr));gap:16px}
.gallery{display:grid;grid-template-columns:repeat(auto-fill,minmax(220px,1fr));gap:14px}
.gallery.wide{grid-template-columns:repeat(auto-fill,minmax(520px,1fr))}
figure.fig{margin:0;background:var(--surface);border:1px solid var(--border);border-radius:12px;padding:8px;overflow:hidden}
figure.fig img{width:100%;height:auto;display:block;border-radius:6px;cursor:zoom-in;background:#fff}
figcaption{color:var(--ink-2);font-size:12px;padding:6px 4px 0}
.tablewrap{overflow:auto;max-height:520px;border:1px solid var(--border);border-radius:10px}
table{border-collapse:collapse;width:100%;font-size:12.5px}
caption{text-align:left;color:var(--ink-2);padding:6px 10px}
th,td{padding:6px 10px;border-bottom:1px solid var(--grid);text-align:left;white-space:nowrap}
td.num{text-align:right;font-variant-numeric:tabular-nums}
td.wrap{white-space:normal;min-width:320px;max-width:640px}
thead th{position:sticky;top:0;background:var(--surface-2);cursor:pointer;user-select:none;font-weight:600;color:var(--ink-2)}
thead th:hover{color:var(--ink)}thead th.asc::after{content:" ▲";font-size:9px}thead th.desc::after{content:" ▼";font-size:9px}
tbody tr:hover{background:var(--accent-wash)}
input.tsearch{margin:0 0 8px;padding:6px 10px;border:1px solid var(--border);border-radius:8px;background:var(--surface);color:var(--ink);font:inherit;font-size:12.5px;width:260px}
.chart{margin:6px 0 12px}.charttitle{font-size:12.5px;color:var(--ink-2);margin-bottom:4px}
svg.hbar text{font:11px system-ui,-apple-system,"Segoe UI",sans-serif}svg.hbar .lab{fill:var(--ink-2)}svg.hbar .val{fill:var(--ink)}
svg.hbar .tick{fill:var(--ink-2);font-variant-numeric:tabular-nums}svg.hbar .axis{stroke:var(--axis);stroke-width:1}
svg.hbar .hit{fill:transparent}svg.hbar g.bar:hover .hit{fill:var(--accent-wash)}
.tabs{display:flex;gap:4px;border-bottom:1px solid var(--border);margin:8px 0 12px;flex-wrap:wrap}
.tabs button{border:0;background:none;padding:7px 12px;color:var(--ink-2);font:inherit;font-size:13px;cursor:pointer;border-bottom:2px solid transparent}
.tabs button.on{color:var(--ink);border-bottom-color:var(--accent)}
.tabpane{display:none}.tabpane.on{display:block}
.muted{color:var(--ink-2)}.small{font-size:12px}
.note{border-left:3px solid var(--accent);background:var(--accent-wash);padding:10px 14px;border-radius:0 10px 10px 0;margin:10px 0;font-size:13px}
.warn{border-left-color:var(--warning)}
dl.kv{display:grid;grid-template-columns:max-content 1fr;gap:4px 16px;margin:0;font-size:13px}
dl.kv dt{color:var(--ink-2)}dl.kv dd{margin:0;font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:12px;word-break:break-word}
code,pre{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:12px}
pre{background:var(--surface-2);padding:12px;border-radius:10px;overflow:auto;max-height:420px}
#lb{position:fixed;inset:0;background:rgba(0,0,0,.82);display:none;align-items:center;justify-content:center;z-index:50;cursor:zoom-out}
#lb img{max-width:96vw;max-height:94vh;background:#fff;border-radius:6px}
footer{color:var(--ink-2);font-size:12px;margin-top:50px;border-top:1px solid var(--border);padding-top:14px}
@media (max-width:900px){.layout{grid-template-columns:1fr}nav.side{position:static;height:auto}main{padding:18px}}
@media print{nav.side{display:none}.layout{display:block}.card,figure.fig{break-inside:avoid;box-shadow:none}.tablewrap{max-height:none}}
"""

JS = r"""
function sortTable(th){const t=th.closest('table'),i=[...th.parentNode.children].indexOf(th),b=t.tBodies[0];
const dir=th.classList.contains('asc')?-1:1;[...th.parentNode.children].forEach(x=>x.classList.remove('asc','desc'));
th.classList.add(dir>0?'asc':'desc');const rows=[...b.rows];
rows.sort((a,c)=>{const x=a.cells[i],y=c.cells[i],xv=x.dataset.v,yv=y.dataset.v;
if(xv!==''&&yv!==''&&xv!==undefined&&yv!==undefined){return dir*(parseFloat(xv)-parseFloat(yv))}
return dir*x.textContent.localeCompare(y.textContent,undefined,{numeric:true})});rows.forEach(r=>b.appendChild(r))}
document.addEventListener('click',e=>{if(e.target.tagName==='TH'&&e.target.closest('table.sortable'))sortTable(e.target)});
function filterTable(inp,id){const q=inp.value.toLowerCase();document.querySelectorAll('#'+id+' tbody tr').forEach(r=>{
r.style.display=r.textContent.toLowerCase().includes(q)?'':'none'})}
function lightbox(img){const lb=document.getElementById('lb');lb.querySelector('img').src=img.src;lb.style.display='flex'}
function tab(btn,group,name){document.querySelectorAll('[data-tabgroup="'+group+'"]').forEach(x=>x.classList.toggle('on',x.dataset.tab===name));
btn.parentNode.querySelectorAll('button').forEach(b=>b.classList.toggle('on',b===btn))}
function toggleTheme(){const r=document.documentElement,cur=r.dataset.theme||(matchMedia('(prefers-color-scheme: dark)').matches?'dark':'light');
r.dataset.theme=cur==='dark'?'light':'dark'}
function expandAll(open){document.querySelectorAll('details').forEach(d=>d.open=open)}
document.addEventListener('DOMContentLoaded',()=>{const links=[...document.querySelectorAll('nav.side a[href^="#"]')];
const obs=new IntersectionObserver(es=>{es.forEach(e=>{if(e.isIntersecting){links.forEach(l=>l.classList.toggle('active',l.getAttribute('href')==='#'+e.target.id))}})},{rootMargin:'0px 0px -70% 0px'});
document.querySelectorAll('section[id]').forEach(s=>obs.observe(s));
document.addEventListener('keydown',e=>{if(e.key==='Escape')document.getElementById('lb').style.display='none'})});
"""
