"""Shared offline HTML helpers for the gene toy figures."""
import base64
import hashlib
import html
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ASSETS = {}


def uri(path, mime):
    data = path.read_bytes()
    ASSETS[str(path.relative_to(ROOT))] = hashlib.sha256(data).hexdigest()
    return f"data:{mime};base64," + base64.b64encode(data).decode("ascii")


def download(path, label, mime):
    return (f'<a download="{html.escape(path.name)}" href="{uri(path, mime)}">'
            f'{html.escape(label)}</a>')


def figure(path, caption):
    return (f'<figure><img src="{uri(path, "image/png")}" '
            f'alt="{html.escape(caption)}" loading="lazy">'
            f'<figcaption>{html.escape(caption)} · '
            f'{download(path.with_suffix(".pdf"), "Download PDF", "application/pdf")}'
            '</figcaption></figure>')


CSS = """
:root{color-scheme:light;--ink:#1e3040;--muted:#566779;--accent:#17685f;--line:#dce4e8}
*{box-sizing:border-box}html{scroll-behavior:smooth;scroll-padding-top:5rem}
body{margin:0;color:var(--ink);background:#f5f7f8;font:17px/1.65 system-ui,-apple-system,sans-serif}
header{background:#102f3b;color:#fff;padding:4rem max(6vw,calc((100vw - 1100px)/2)) 3rem}
header p{max-width:820px;color:#d4e3e7;font-size:1.15rem}.eyebrow{letter-spacing:.12em;text-transform:uppercase;font-size:.78rem;color:#9fd6cd}
h1{font-size:clamp(2.1rem,5vw,3.6rem);line-height:1.12;max-width:900px;margin:1rem 0}
h2{font-size:1.8rem;line-height:1.25;margin:3rem 0 1rem}h3{font-size:1.35rem;margin:2.5rem 0 1rem}
nav{position:sticky;top:0;background:#fff;border-bottom:1px solid var(--line);z-index:1;padding:.8rem 4vw;display:flex;gap:1.5rem;overflow-x:auto;white-space:nowrap;font-size:.9rem}
a{color:var(--accent);text-underline-offset:3px}nav a{text-decoration:none;font-weight:600}
main{max-width:1180px;margin:auto;padding:1rem 3rem 4rem;background:#fff}
p,li{max-width:960px}li{margin:.4rem 0}figure{margin:2rem 0;border:1px solid var(--line);border-radius:10px;overflow:hidden;background:#fff}
img{display:block;width:100%;height:auto}figcaption{background:#f4f7f8;padding:1rem 1.3rem;font-size:.9rem;color:var(--muted)}
.note{padding:1.2rem 1.5rem;background:#edf6f3;border-left:4px solid var(--accent);margin:1.5rem 0}
.formula{font-family:Georgia,serif;font-size:1.25rem;background:#f5f7f8;border-radius:8px;padding:1.2rem;overflow-x:auto;white-space:nowrap}
.stats{display:grid;grid-template-columns:repeat(3,1fr);gap:1rem;margin:2rem 0}.stat{background:#f0f5f6;border-radius:8px;padding:1.2rem}.stat b{display:block;font-size:1.8rem;line-height:1.3}.stat span{font-size:.88rem;color:var(--muted)}
table{border-collapse:collapse;width:100%;font-size:.9rem;margin:1.5rem 0}th,td{padding:.75rem;border-bottom:1px solid var(--line);text-align:left}th{background:#edf3f4}tbody tr:nth-child(even){background:#f8fafb}
.table-scroll{overflow-x:auto}code{font-size:.88em;overflow-wrap:anywhere}pre{background:#f3f6f7;padding:1rem;overflow:auto;white-space:pre-wrap;font-size:.88rem}
details{margin:1.5rem 0;padding:1rem;border:1px solid var(--line);border-radius:8px}summary{cursor:pointer;font-weight:650;color:var(--accent)}
.downloads{display:flex;flex-wrap:wrap;gap:.6rem 1.4rem;font-size:.9rem}.small,footer{font-size:.85rem;color:var(--muted)}footer{margin-top:3rem;border-top:1px solid var(--line);padding-top:1.2rem}
@media(max-width:650px){main{padding:1rem}header{padding:2.5rem 1.2rem}.stats{grid-template-columns:1fr}.stat b{font-size:1.5rem}th,td{padding:.5rem}nav{gap:1rem}h2{font-size:1.5rem}}
@media print{body,main{background:white}header{background:white;color:#102f3b;padding:0}header p{color:#566779}nav{display:none}main{padding:0;max-width:none}figure{break-inside:avoid}a{color:inherit}.downloads{display:none}details{display:block}h2,h3{break-after:avoid}}
"""
