"""Side-by-side B-rep views of one part built by Nano (tools/brep_view.mjs) and by OCCT
(tools/brep_view_occt.py), rendered alike by tools/brep_view.py: Nano on top, OCCT below.
usage: python3 tools/compare_view.py DEFS.json PART out.png [--views el,az ...]"""
import subprocess, sys, os, tempfile
from PIL import Image, ImageDraw
defs, part, out = sys.argv[1:4]
views = sys.argv[sys.argv.index('--views'):] if '--views' in sys.argv else []
here = os.path.dirname(os.path.abspath(__file__))
tmp = tempfile.mkdtemp()
rows = []
for label, cmd in [('Nano Kernel', ['node', f'{here}/brep_view.mjs', defs, part]), ('OCCT 8.0.1', ['python3', f'{here}/brep_view_occt.py', defs, part])]:
    js, png = f'{tmp}/{label[:4]}.json', f'{tmp}/{label[:4]}.png'
    r = subprocess.run(cmd, stdout=open(js, 'w'), stderr=subprocess.PIPE, timeout=600)
    ok = r.returncode == 0 and os.path.getsize(js) > 0
    if ok:
        ok = subprocess.run(['python3', f'{here}/brep_view.py', js, png] + views, stderr=subprocess.PIPE).returncode == 0
    if ok:
        im = Image.open(png).convert('RGB')
    else:
        why = 'crashed' if r.returncode < 0 else (r.stderr.decode().strip().splitlines() or ['failed'])[-1][:90]
        im = Image.new('RGB', (rows[0].width if rows else 1540, 200), 'white')
        ImageDraw.Draw(im).text((20, 90), f'no result: {why}', fill='black')
    band = Image.new('RGB', (im.width, 34), (235, 235, 235))
    ImageDraw.Draw(band).text((12, 10), f'{label}: {part}', fill='black')
    rows.append(Image.fromarray(__import__('numpy').vstack([__import__('numpy').array(band), __import__('numpy').array(im)])))
w = max(r.width for r in rows)
canvas = Image.new('RGB', (w, sum(r.height for r in rows)), 'white')
y = 0
for r in rows:
    canvas.paste(r, (0, y)); y += r.height
canvas.save(out)
print(out)
