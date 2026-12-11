#!/usr/bin/env python3
"""index.html med lenker til alle rapporter i resultater/ (GitHub Pages)."""
import json, pathlib, html
rader = []
for m in sorted(pathlib.Path("resultater").glob("*/meta.json"), key=lambda p: p.stat().st_mtime, reverse=True):
    j = json.load(open(m, encoding="utf-8")); d = m.parent
    rader.append(f"<tr><td><a href='{d.as_posix()}/rapport.html'>{html.escape(j['jobb']['navn'])}</a></td>"
                 f"<td>{html.escape(j['jobb']['scenario']['modus'])}</td><td>{html.escape(j['jobb']['losne']['kilde'])}</td>"
                 f"<td>{j['antall_kjoringer']}</td><td>{j.get('laget', j['jobb'].get('laget', ''))[:10]}</td></tr>")
pathlib.Path("index.html").write_text(f"""<!doctype html><html lang="no"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>AvaFrame veg</title>
<style>body{{font:14px system-ui,Segoe UI,Arial;max-width:900px;margin:auto;padding:16px}}td,th{{padding:4px 8px;border-bottom:1px solid #ddd;text-align:left}}</style></head>
<body><h1>AvaFrame veg – resultater</h1><p><a href="kartside/avaframe_veg_jobb.html">Lag ny jobbfil</a></p>
<table><tr><th>Jobb</th><th>Scenario</th><th>Løsneområder</th><th>Kjøringer</th><th>Dato</th></tr>{''.join(rader)}</table></body></html>""", encoding="utf-8")
