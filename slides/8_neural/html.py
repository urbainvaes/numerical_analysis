"""HTML version of Typst slides with pdfpc videos: one SVG per page (typst's SVG
export) and, over each poster, the video it stands for.

Usage: python3 html.py SLIDES.typ OUTDIR [PDF-URL]

The PDF (SLIDES.pdf, made by `typst-pdfpc SLIDES.typ`) gives the position of the
links: `pdfpc-video:` links become <video> elements, web links stay clickable.
OUTDIR then holds index.html, the SVGs and a copy of the videos; open
index.html directly or put the directory on a web server. The "PDF" link
points to a copy of the PDF in OUTDIR, or to PDF-URL if given.
"""

import json
import pathlib
import shutil
import subprocess
import sys

src, out = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
pdf = src.with_suffix(".pdf")
pdf_url = sys.argv[3] if len(sys.argv) > 3 else pdf.name
title = src.stem
out.mkdir(parents=True, exist_ok=True)
for old in out.glob("slide-*.svg"):
    old.unlink()

subprocess.run(["typst", "compile", src, out / "slide-{0p}.svg"], check=True)
svgs = sorted(p.name for p in out.glob("slide-*.svg"))

# Links of each page, from the PDF
data = json.loads(subprocess.run(["qpdf", "--json", pdf], check=True,
                                 capture_output=True, text=True).stdout)
objects = data["qpdf"][1]


def resolve(x):
    return objects["obj:" + x]["value"] if isinstance(x, str) and x.endswith(" R") else x


slides = []
for page in data["pages"]:
    p = resolve(page["object"])
    x0, y0, x1, y1 = p["/MediaBox"]
    w, h = x1 - x0, y1 - y0
    items = []
    for a in resolve(p.get("/Annots", [])):
        a = resolve(a)
        action = resolve(a.get("/A", {}))
        uri = action.get("/URI", "").removeprefix("u:")
        if not uri:
            continue
        r0, s0, r1, s1 = a["/Rect"]
        box = [100 * (r0 - x0) / w, 100 * (y1 - s1) / h, 100 * (r1 - r0) / w, 100 * (s1 - s0) / h]
        if uri.startswith("pdfpc-video:"):
            path, _, opts = uri.removeprefix("pdfpc-video:").partition("?")
            items.append({"video": path, "box": box, "loop": "loop" in opts.split("&")})
            dest = out / path
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(pdf.parent / path, dest)
            poster = pdf.parent / pathlib.Path(path).with_suffix(".png")
            if poster.exists():
                shutil.copy(poster, dest.with_suffix(".png"))
                items[-1]["poster"] = str(pathlib.Path(path).with_suffix(".png"))
        else:
            items.append({"href": uri, "box": box})
    slides.append(items)

assert len(slides) == len(svgs), (len(slides), len(svgs))
if len(sys.argv) <= 3:
    shutil.copy(pdf, out / pdf.name)
deck = [{"svg": s, "items": i} for s, i in zip(svgs, slides)]
aspect = f"{w:.3f} / {h:.3f}"

(out / "index.html").write_text(f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<style>
  html, body {{ margin: 0; height: 100%; background: #222; overflow: hidden; }}
  #slide {{ position: absolute; inset: 0; margin: auto; aspect-ratio: {aspect};
           width: min(100vw, calc(100vh * {aspect})); background: white; }}
  #slide > img {{ width: 100%; height: 100%; display: block; }}
  #slide video, #slide a {{ position: absolute; }}
  #slide video {{ object-fit: contain; background: white; }}
  #bar {{ position: fixed; bottom: 0; right: 0; padding: 4px 10px; font: 13px system-ui, sans-serif;
          color: #ccc; background: rgba(0,0,0,.5); border-top-left-radius: 6px; }}
  #bar a, #bar button {{ color: inherit; background: none; border: 0; font: inherit; cursor: pointer; }}
</style>
</head>
<body>
<div id="slide"></div>
<div id="bar">
  <button id="prev" aria-label="Previous slide">&#9664;</button>
  <span id="num"></span>
  <button id="next" aria-label="Next slide">&#9654;</button>
  &middot; <a href="{pdf_url}">PDF</a>
</div>
<script>
const deck = {json.dumps(deck)};
const slide = document.getElementById("slide");
let n = 0;
function pct(b) {{ return `left:${{b[0]}}%;top:${{b[1]}}%;width:${{b[2]}}%;height:${{b[3]}}%`; }}
function show(k) {{
  n = Math.max(0, Math.min(deck.length - 1, k));
  const s = deck[n];
  slide.innerHTML = `<img src="${{s.svg}}" alt="Slide ${{n + 1}}">`;
  for (const it of s.items) {{
    if (it.video) {{
      const v = document.createElement("video");
      Object.assign(v, {{ src: it.video, controls: true, muted: true, autoplay: true,
                         playsInline: true, loop: it.loop }});
      if (it.poster) v.poster = it.poster;
      v.style.cssText = pct(it.box);
      slide.append(v);
    }} else {{
      const a = document.createElement("a");
      a.href = it.href; a.target = "_blank"; a.rel = "noopener";
      a.style.cssText = pct(it.box);
      slide.append(a);
    }}
  }}
  document.getElementById("num").textContent = `${{n + 1}} / ${{deck.length}}`;
  history.replaceState(null, "", "#" + (n + 1));
  const next = deck[n + 1];
  if (next) new Image().src = next.svg;
}}
document.getElementById("prev").onclick = () => show(n - 1);
document.getElementById("next").onclick = () => show(n + 1);
document.addEventListener("keydown", e => {{
  if (["ArrowRight", "ArrowDown", "PageDown", " "].includes(e.key)) {{ e.preventDefault(); show(n + 1); }}
  else if (["ArrowLeft", "ArrowUp", "PageUp", "Backspace"].includes(e.key)) {{ e.preventDefault(); show(n - 1); }}
  else if (e.key === "Home") show(0);
  else if (e.key === "End") show(deck.length - 1);
}});
let x0 = null;
slide.addEventListener("touchstart", e => {{ x0 = e.touches[0].clientX; }}, {{ passive: true }});
slide.addEventListener("touchend", e => {{
  const dx = e.changedTouches[0].clientX - x0;
  if (Math.abs(dx) > 40) show(n + (dx < 0 ? 1 : -1));
}});
show((parseInt(location.hash.slice(1)) || 1) - 1);
</script>
</body>
</html>
""")
print(f"{out / 'index.html'}: {len(deck)} slides")
