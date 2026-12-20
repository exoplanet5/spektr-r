"""Build the bilingual report page docs/index.html from report/spektr-r_report.md and report/spektr-r_report.zh.md.

One page, two languages (switch in the sidebar, remembered per browser; ?lang=zh or ?lang=en in the URL forces one).
Figures are embedded once as 2400-px JPEGs and shared by both languages; each links to the full-resolution PNG, copied
to docs/plots/.  The interactive view tumbling_3d.html is copied to docs/ as well, so docs/ is a complete site
(GitHub Pages root).  Run from the project folder.  Page builder after ~/ciscluar/Change3/src/build_report.py.
"""
import base64, io, json, re, html, shutil
from pathlib import Path
import markdown
from markdown.extensions.toc import slugify_unicode
from PIL import Image

LANGS = {"en": Path("report/spektr-r_report.md"), "zh": Path("report/spektr-r_report.zh.md")}
SRC_DIR = Path("report")
OUT = Path("docs/index.html")
(OUT.parent / "plots").mkdir(parents=True, exist_ok=True)
EMBED_W = 2400
FIGS = {}


def embed(src):
    key = Path(src).stem
    if key not in FIGS:
        png = (SRC_DIR / src).resolve()
        shutil.copy2(png, OUT.parent / "plots" / png.name)             # the full-resolution figure the page links to
        im = Image.open(png).convert("RGB")
        if im.width > EMBED_W:
            im = im.resize((EMBED_W, round(im.height * EMBED_W / im.width)), Image.LANCZOS)
        b = io.BytesIO(); im.save(b, "JPEG", quality=86, optimize=True, progressive=True)
        FIGS[key] = "data:image/jpeg;base64," + base64.b64encode(b.getvalue()).decode()
    return key


CJK_END = re.compile(r"[\u3000-\u303f\u4e00-\u9fff\uff00-\uffef]$")
BLOCK = re.compile(r"^\s*([-*+] |\d+\. |\||#|!\[|---)")


def join_cjk(text):
    """Join soft-wrapped lines after Chinese text, so the wrap does not become a visible space."""
    out = []
    for line in text.split("\n"):
        if out and line.strip() and not BLOCK.match(line) and CJK_END.search(out[-1].rstrip()):
            out[-1] = out[-1].rstrip() + line.strip()
        else:
            out.append(line)
    return "\n".join(out)


def convert(path, lang):
    md = markdown.Markdown(extensions=["tables", "toc"],
                           extension_configs={"toc": {"toc_depth": "2-2", "slugify": slugify_unicode}})
    text = path.read_text()
    body = md.convert(join_cjk(text) if lang == "zh" else text)
    pat = re.compile(r'<p><img alt="([^"]*)" src="([^"]+)" ?/?>\s*<em>(.*?)</em></p>', re.S)
    body = pat.sub(lambda m: (f'<figure><a href="plots/{Path(m.group(2)).name}" target="_blank"><img alt="{html.escape(m.group(1))}" '
                              f'data-fig="{embed(m.group(2))}"></a><figcaption>{m.group(3)}</figcaption></figure>'), body)
    body = body.replace("<table>", '<div class="tw"><table>').replace("</table>", "</table></div>")
    body = re.sub(r'id="', f'id="{lang}-', body)
    toc = re.sub(r'href="#', f'href="#{lang}-', md.toc)
    title = re.sub("<[^>]+>", "", re.search(r"<h1[^>]*>(.*?)</h1>", body).group(1))
    return body, toc, title


parts = {lang: convert(p, lang) for lang, p in LANGS.items()}
navs = "".join(f'<div class="lang-{l}" lang="{"zh-Hans" if l == "zh" else "en"}">{t}</div>' for l, (_, t, _) in parts.items())
arts = "".join(f'<article class="lang-{l}" lang="{"zh-Hans" if l == "zh" else "en"}">{b}</article>' for l, (b, _, _) in parts.items())
titles = {l: t for l, (_, _, t) in parts.items()}

page = f"""<!doctype html>
<html lang="en" data-lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Spektr-R orbit and tumbling report · 轨道与翻滚状态报告</title>
<script>
(function () {{
  var q = new URLSearchParams(location.search).get("lang"), l = null;
  try {{ l = localStorage.getItem("report-lang"); }} catch (e) {{}}
  l = (q === "zh" || q === "en") ? q : (l || ((navigator.language || "").toLowerCase().indexOf("zh") === 0 ? "zh" : "en"));
  document.documentElement.dataset.lang = l;
  document.documentElement.lang = l === "zh" ? "zh-Hans" : "en";
}})();
</script>
<style>
:root {{
  --bg: #0f1216; --panel: #151a20; --fg: #d9dee4; --dim: #9aa4ae; --line: #2a323c;
  --accent: #4fc3f7; --code: #1b2128;
  --mono: Menlo, "SF Mono", Consolas, "PingFang SC", "Hiragino Sans GB", "Noto Sans CJK SC", "Microsoft YaHei", monospace;
  --sans: -apple-system, BlinkMacSystemFont, "Segoe UI", Helvetica, Arial, "PingFang SC", "Hiragino Sans GB",
          "Noto Sans CJK SC", "Microsoft YaHei", sans-serif;
}}
@media (prefers-color-scheme: light) {{
  :root:not([data-theme="dark"]) {{
    --bg: #fbfbfa; --panel: #f1f2f3; --fg: #1d2329; --dim: #5d6873; --line: #d5d9de; --accent: #0277bd; --code: #eceef0;
  }}
}}
:root[data-theme="light"] {{
  --bg: #fbfbfa; --panel: #f1f2f3; --fg: #1d2329; --dim: #5d6873; --line: #d5d9de; --accent: #0277bd; --code: #eceef0;
}}
html[data-lang="en"] .lang-zh, html[data-lang="zh"] .lang-en {{ display: none; }}
* {{ box-sizing: border-box; }}
html {{ scroll-behavior: smooth; }}
body {{ margin: 0; background: var(--bg); color: var(--fg); font: 16px/1.6 var(--sans); }}
article[lang="zh-Hans"] {{ line-height: 1.8; }}
.wrap {{ display: grid; grid-template-columns: 250px minmax(0, 1fr); gap: 40px; max-width: 1320px; margin: 0 auto; padding: 32px 24px 64px; }}
nav {{ position: sticky; top: 24px; align-self: start; max-height: calc(100vh - 48px); overflow: auto; font: 13px/1.5 var(--mono); }}
nav ul {{ list-style: none; margin: 0; padding: 0; }}
nav li {{ margin: 0 0 6px; }}
nav a {{ color: var(--dim); text-decoration: none; }}
nav a:hover, nav a.on {{ color: var(--accent); }}
.ctl {{ display: flex; gap: 6px; flex-wrap: wrap; margin-bottom: 18px; }}
.ctl button {{ background: none; border: 1px solid var(--line); color: var(--dim); font: 12px var(--mono);
  padding: 4px 10px; border-radius: 4px; cursor: pointer; }}
.ctl button[aria-pressed="true"] {{ color: var(--accent); border-color: var(--accent); }}
main {{ min-width: 0; max-width: 980px; overflow-wrap: break-word; }}
h1, h2, h3 {{ font-family: var(--mono); font-weight: 600; line-height: 1.35; }}
h1 {{ font-size: 1.75rem; margin: 0 0 6px; }}
h1 + p {{ color: var(--dim); font-family: var(--mono); font-size: 0.9rem; margin-top: 0; }}
h2 {{ font-size: 1.3rem; margin: 2.2em 0 0.7em; padding-top: 0.4em; scroll-margin-top: 16px; }}
h3 {{ font-size: 1.05rem; margin: 1.6em 0 0.5em; color: var(--accent); }}
hr {{ border: 0; border-top: 1px solid var(--line); margin: 2.4em 0 0; }}
a {{ color: var(--accent); }}
code {{ font: 0.86em var(--mono); background: var(--code); padding: 1px 5px; border-radius: 3px; overflow-wrap: anywhere; }}
ul, ol {{ padding-left: 1.3em; }}
li {{ margin: 0.25em 0; }}
.tw {{ overflow-x: auto; margin: 1em 0 1.3em; border: 1px solid var(--line); border-radius: 6px; }}
table {{ border-collapse: collapse; width: 100%; font-size: 0.86rem; font-variant-numeric: tabular-nums; }}
th, td {{ padding: 7px 10px; border-bottom: 1px solid var(--line); text-align: left; vertical-align: top; }}
th {{ background: var(--panel); font-family: var(--mono); font-weight: 600; font-size: 0.8rem; color: var(--dim); }}
tr:last-child td {{ border-bottom: 0; }}
figure {{ margin: 1.6em 0 1.8em; }}
figure img {{ display: block; width: 100%; height: auto; min-height: 120px; border: 1px solid var(--line); border-radius: 4px; background: #0f1216; }}
figcaption {{ font-size: 0.85rem; color: var(--dim); margin-top: 8px; }}
article > p:last-child {{ color: var(--dim); font-size: 0.85rem; }}
@media (max-width: 900px) {{
  .wrap {{ grid-template-columns: minmax(0, 1fr); gap: 0; padding: 20px 16px 48px; }}
  nav {{ position: static; max-height: none; margin-bottom: 18px; padding-bottom: 12px; border-bottom: 1px solid var(--line); }}
  h1 {{ font-size: 1.4rem; }}
}}
</style>
</head>
<body>
<div class="wrap">
<nav>
<div class="ctl">
<button data-set-lang="en">English</button><button data-set-lang="zh">中文</button>
<button id="theme"><span class="lang-en">light / dark</span><span class="lang-zh">明 / 暗</span></button>
</div>
{navs}
</nav>
<main>
{arts}
</main>
</div>
<script>
var FIGS = {json.dumps(FIGS)};
var TITLES = {json.dumps(titles, ensure_ascii=False)};
(function () {{
  var r = document.documentElement;
  document.querySelectorAll("img[data-fig]").forEach(function (im) {{ im.src = FIGS[im.dataset.fig]; }});
  function setLang(l) {{
    r.dataset.lang = l; r.lang = l === "zh" ? "zh-Hans" : "en";
    document.title = TITLES[l];
    document.querySelectorAll("[data-set-lang]").forEach(function (b) {{ b.setAttribute("aria-pressed", b.dataset.setLang === l); }});
    try {{ localStorage.setItem("report-lang", l); }} catch (e) {{}}
    spy();
  }}
  document.querySelectorAll("[data-set-lang]").forEach(function (b) {{
    b.onclick = function () {{
      // keep the reader at the same section when switching language
      var cur = document.querySelector("nav .lang-" + r.dataset.lang + " a.on"), idx = -1;
      if (cur) idx = Array.from(document.querySelectorAll("nav .lang-" + r.dataset.lang + " a")).indexOf(cur);
      setLang(b.dataset.setLang);
      if (idx > 0) {{
        var a = document.querySelectorAll("nav .lang-" + b.dataset.setLang + " a")[idx];
        var s = a && document.getElementById(decodeURIComponent(a.hash.slice(1)));
        if (s) s.scrollIntoView({{ behavior: "instant" }});
      }}
    }};
  }});
  try {{ var t = localStorage.getItem("report-theme"); if (t) r.dataset.theme = t; }} catch (e) {{}}
  document.getElementById("theme").onclick = function () {{
    var dark = r.dataset.theme ? r.dataset.theme === "dark" : !matchMedia("(prefers-color-scheme: light)").matches;
    r.dataset.theme = dark ? "light" : "dark";
    try {{ localStorage.setItem("report-theme", r.dataset.theme); }} catch (e) {{}}
  }};
  function spy() {{
    var links = Array.from(document.querySelectorAll("nav .lang-" + r.dataset.lang + " a")), k = 0;
    links.forEach(function (a, i) {{
      var s = document.getElementById(decodeURIComponent(a.hash.slice(1)));
      if (s && s.getBoundingClientRect().top < 120) k = i;
    }});
    document.querySelectorAll("nav a").forEach(function (a) {{ a.classList.remove("on"); }});
    if (links[k]) links[k].classList.add("on");
  }}
  addEventListener("scroll", spy, {{ passive: true }});
  setLang(r.dataset.lang);
}})();
</script>
</body>
</html>
"""
OUT.write_text(page)
shutil.copy2("tumbling_3d.html", OUT.parent / "tumbling_3d.html")
(OUT.parent / ".nojekyll").write_text("")
n = {l: b.count("<figure>") for l, (b, _, _) in parts.items()}
print(f"wrote {OUT}  {OUT.stat().st_size / 1e6:.1f} MB; {len(FIGS)} embedded figures; figures per language {n}")
