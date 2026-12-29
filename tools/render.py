"""Render Markdown write-ups to PDF in the house style.

House style: Newsreader, black text on white, and only three kinds of
emphasis (size, italics, bold). Math is typeset with KaTeX.

Usage:
    python tools/render.py FILE.md [FILE2.md ...]     # writes FILE.pdf next to each
    python tools/render.py --all                      # every write-up in the repo

Requires Microsoft Edge or Google Chrome (headless printing). Fonts and
the renderers are loaded from public CDNs at print time. Without access to
the CDNs, set RENDER_ASSETS to a folder where this has been run:
    npm i @fontsource-variable/newsreader katex@0.16.11 marked@12.0.2

Same renderer as Puckett_Math, with support for figures added.
"""
import html, json, os, pathlib, subprocess, sys, tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
BROWSERS = [
    r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
    r"C:\Program Files\Google\Chrome\Application\chrome.exe",
    "/usr/bin/google-chrome", "/usr/bin/chromium",
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
]

CSS = """
@page { size: Letter; margin: 1in 1.1in; }
html { color: #000; background: #fff; }
body { font-family: 'Newsreader', Georgia, serif; font-size: 12pt; line-height: 1.55;
       font-optical-sizing: auto; max-width: 6.3in; margin: 0 auto; }
h1 { font-size: 23pt; font-weight: 600; line-height: 1.2; margin: 0 0 .5em; }
h2 { font-size: 16pt; font-weight: 600; margin: 1.6em 0 .4em; }
h3 { font-size: 13pt; font-weight: 600; font-style: italic; margin: 1.3em 0 .3em; }
p, li { margin: 0 0 .75em; }
a { color: #000; text-decoration: underline; text-decoration-thickness: .5px; }
code { font-family: 'Newsreader', serif; font-style: italic; }
pre { font-family: 'Newsreader', serif; white-space: pre-wrap; }
blockquote { margin: 1em 0; padding: 0 0 0 1.2em; font-style: italic; border: 0; }
table { border-collapse: collapse; margin: 1em 0; font-size: 11pt; }
th, td { padding: .25em .7em; text-align: left; vertical-align: top; border: 0; }
th { font-weight: 600; }
hr { border: 0; text-align: center; margin: 1.5em 0; }
hr:after { content: "*  *  *"; }
.katex { font-size: 1.05em; color: #000; }
.katex-display { margin: .9em 0; }
img { display: block; max-width: 100%; max-height: 5.6in; margin: 1em auto; }
h1, h2, h3 { break-after: avoid; }
tr, img { break-inside: avoid; }
"""

CDN = """<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Newsreader:ital,opsz,wght@0,6..72,400;0,6..72,600;1,6..72,400;1,6..72,600&display=block">
<link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.css">
<script src="https://cdn.jsdelivr.net/npm/marked@12.0.2/marked.min.js"></script>
<script src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.js"></script>"""


def assets():
    """tags that load the font and the renderers, from the CDNs or from a local npm folder"""
    local = os.environ.get("RENDER_ASSETS")
    if not local:
        return CDN
    m = pathlib.Path(local).resolve() / "node_modules"
    font = m / "@fontsource-variable/newsreader/files"
    faces = "".join(
        f"@font-face {{ font-family: 'Newsreader'; font-style: {s}; font-weight: 200 800; "
        f"src: url('{(font / f'newsreader-{sub}-opsz-{s}.woff2').as_uri()}') format('woff2'); unicode-range: {rng}; }}"
        for s in ("normal", "italic")
        for sub, rng in (("latin-ext", "U+0100-02BA, U+1E00-1E9F, U+20A0-20C0"),
                         ("latin", "U+0000-00FF, U+0131, U+0152-0153, U+02BB-02BC, U+02C6, U+02DA, U+02DC, "
                                   "U+2000-206F, U+20AC, U+2122, U+2191, U+2193, U+2212, U+2215")))
    return (f"<style>{faces}</style><link rel='stylesheet' href='{(m / 'katex/dist/katex.min.css').as_uri()}'>"
            f"<script src='{(m / 'marked/marked.min.js').as_uri()}'></script>"
            f"<script src='{(m / 'katex/dist/katex.min.js').as_uri()}'></script>")

TEMPLATE = """<!DOCTYPE html><html><head><meta charset="utf-8"><title>{title}</title>
<base href="{base}">{assets}
<style>{css}</style></head><body><main id="doc"></main>
<script>
const src = {src};
// Protect math from the Markdown parser, then typeset it with KaTeX.
const math = [];
const keep = (tex, display) => {{ math.push([tex, display]); return '\\u0000' + (math.length - 1) + '\\u0000'; }};
let s = src.replace(/\\$\\$([\\s\\S]+?)\\$\\$/g, (_, t) => keep(t, true))
           .replace(/(^|[^\\\\$])\\$([^$\\n]+?)\\$/g, (_, pre, t) => pre + keep(t, false));
let out = marked.parse(s);
out = out.replace(/\\u0000(\\d+)\\u0000/g, (_, i) => {{
  const [tex, display] = math[+i];
  try {{ return katex.renderToString(tex, {{displayMode: display, throwOnError: false}}); }}
  catch (e) {{ return tex; }}
}});
document.getElementById('doc').innerHTML = out;
document.fonts.ready.then(() => document.body.setAttribute('data-ready', '1'));
</script></body></html>"""


def browser():
    for b in BROWSERS:
        if os.path.exists(b):
            return b
    sys.exit("No Edge or Chrome found.")


def render(md_path: pathlib.Path) -> pathlib.Path:
    text = md_path.read_text(encoding="utf-8")
    title = next((l.lstrip("# ").strip() for l in text.splitlines() if l.startswith("# ")), md_path.stem)
    page = TEMPLATE.format(title=html.escape(title), css=CSS, src=json.dumps(text).replace("</", "<\\/"),
                           base=md_path.parent.as_uri() + "/", assets=assets())
    pdf = md_path.with_suffix(".pdf")
    with tempfile.TemporaryDirectory() as tmp:
        h = pathlib.Path(tmp) / "page.html"
        h.write_text(page, encoding="utf-8")
        before = pdf.stat().st_mtime if pdf.exists() else None
        for i, b in enumerate(x for x in BROWSERS if os.path.exists(x)):
            subprocess.run([b, "--headless=new", "--disable-gpu", "--no-pdf-header-footer", "--allow-file-access-from-files",
                            "--virtual-time-budget=15000", f"--user-data-dir={tmp}/profile{i}",
                            f"--print-to-pdf={pdf}", h.as_uri()],
                           capture_output=True, timeout=120)
            if pdf.exists() and pdf.stat().st_mtime != before:
                return pdf
    sys.exit(f"No browser wrote {pdf}.")


def all_writeups():
    skip = {".git", "node_modules", "archive", "papers"}
    for p in sorted(ROOT.rglob("*.md")):
        if not skip.intersection(p.relative_to(ROOT).parts):
            yield p


if __name__ == "__main__":
    targets = list(all_writeups()) if sys.argv[1:] == ["--all"] else [pathlib.Path(a).resolve() for a in sys.argv[1:]]
    for t in targets:
        print(render(t))
