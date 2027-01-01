"""Build the public report without changing any v1.0.0 measurements or the archived report."""
from pathlib import Path
import re, shutil, posixpath
root=Path(__file__).resolve().parents[1];site=root/'site';docs=root/'docs'
docs.mkdir(exist_ok=True)
repo='https://github.com/Klauscreates/roman-1054-wfi02-4116'
host='https://klauscreates.github.io/roman-1054-wfi02-4116/'
title='The infrared peak near HD 162720'
summary='Inspect 76 nights of VISTA images. A peak appeared at the fixed position on 42 nights and at the co-moving prediction on zero. Its identity is unresolved.'
def read(p):return p.read_text(encoding='utf8')
source=read(root/'epochs/REPORT.html')
def url(m):
    path=m[1]
    if path.startswith(('#','https:')) or path.endswith('.png'):return m[0]
    ref=posixpath.normpath('epochs/'+path)
    assert (root/ref).is_file()
    return 'href="'+repo+'/blob/v1.0.0/'+ref+'"'
source=re.sub(r'href="([^"]+)"',url,source)
meta=f"""<title>{title} · WFI02-4116</title>
<link rel="canonical" href="{host}">
<meta name="description" content="{summary}">
<meta name="theme-color" content="#081422">
<meta property="og:title" content="{title}">
<meta property="og:description" content="{summary}">
<meta property="og:url" content="{host}">
<meta property="og:type" content="website">
<meta property="og:image" content="{host}vista-comparison.png">
<meta property="og:image:alt" content="Three infrared observations of HD 162720 with fixed and co-moving predictions marked.">
<meta name="twitter:card" content="summary_large_image">
<meta name="twitter:title" content="{title}">
<meta name="twitter:description" content="{summary}">
<meta name="twitter:image" content="{host}vista-comparison.png">
<link rel="icon" href="data:,">"""
source=re.sub('<title>.*?</title>',meta,source)
source=source.replace('</style>','\n'+read(site/'viewer.css')+'</style>')
source=source.replace('<main><header>','<main><header class="top"><span>').replace('</header>',f'</span><a href="{repo}">View on GitHub ↗</a></header>')
source=source.replace('Is the infrared source near or far?','Does the faint spot move with the star?')
source=re.sub(r'<p class="lead">.*?</p>', '<p class="lead">On 42 of 76 nights, an infrared peak appeared within 0.25″ of the same sky position. None of the 76 nights showed a peak where a companion moving with HD 162720 would be. The evidence favors a separate source. Its identity and distance remain open questions.</p>', source)
source=source.replace('<aside><b>Catalog status',read(site/'viewer.html')+'\n<aside><b>Catalog status')
source=source.replace('<nav>', '<nav><a href="#nights">Night viewer</a>')
source=source.replace('<footer>',f'<div class="links"><a href="{repo}/issues/1">Follow the investigation</a><a href="{repo}/releases/tag/v1.0.0">Evidence archive</a><a href="vista-comparison.png">Telescope comparison</a><a href="night-counts.png">Night counts</a></div><footer>')
source=source.replace('<table>','<div class="scroll"><table>').replace('</table>','</table></div>').replace('<div class="scroll"><div class="scroll"><table>', '<div><div class="scroll"><table>')
source=source.replace('<html lang="en">','<html lang="en"><head>').replace('<main>', '</head><body><main>')
source=source.replace('</html>', '<script src="observations.js"></script><script src="viewer.js"></script></body></html>')
for path in ['frames.png','positives.png','optical.png','motion.png']:shutil.copyfile(root/'epochs'/path,docs/path)
shutil.copyfile(site/'viewer.js',docs/'viewer.js')
(docs/'.nojekyll').touch()
for path in re.findall('(?:href|src)="([^"]+)"',source):
    if not path.startswith(('https:','#','data:')):assert (docs/path).exists(),path
assert source.count('id="nights"')==1 and source.count('<head>')==source.count('</head>')==1
(docs/'index.html').write_text(source,encoding='utf8')
print('Checked report links and generated the Pages site.')
