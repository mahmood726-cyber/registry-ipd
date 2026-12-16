"""Build this paper's JATS preview package into ../jats/ with the journal's own preview pipeline, without touching the
shared preview folder: the scripts in <issue>/preview/scripts are copied to a temporary folder and run on this paper
only. Needs node, Microsoft Edge, lxml and the journal code (PLAINJOURNAL). ISSN, DOI, article number and date in the
output are simulated placeholders, not facts. Writes jats/article.xml, article.pdf, figures, validation.txt and
fidelity.txt."""
import re, shutil, socket, subprocess, sys, tempfile
from pathlib import Path
PAPER = Path(__file__).resolve().parent.parent
PREVIEW = PAPER.parent.parent / 'preview'
with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
    out = Path(tmp) / 'preview'
    shutil.copytree(PREVIEW / 'scripts', out / 'scripts'); shutil.copytree(PREVIEW / 'pmc-tools', out / 'pmc-tools')
    with socket.socket() as sock:   # a free local port, so another preview build can run at the same time
        sock.bind(('127.0.0.1', 0)); port = sock.getsockname()[1]
    script = out / 'scripts' / 'build.mjs'
    text = script.read_text(encoding='utf-8')
    assert 'const PORT = 8014;' in text
    script.write_text(text.replace('const PORT = 8014;', f'const PORT = {port};'), encoding='utf-8')
    copy = Path(tmp) / 'papers' / PAPER.name
    shutil.copytree(PAPER / 'figures', copy / 'figures'); shutil.copy(PAPER / 'manuscript.md', copy)
    run = subprocess.run(['node', str(out / 'scripts' / 'build.mjs'), PAPER.name], capture_output=True, text=True, encoding='utf-8', errors='replace')
    print(run.stdout[-3000:]); print(run.stderr[-2000:])
    built = out / 'jats' / PAPER.name
    if not (out / 'validation.txt').exists() or not (out / 'fidelity.txt').exists():
        sys.exit('build did not finish')
    dest = PAPER / 'jats'; dest.mkdir(exist_ok=True)
    for f in sorted(built.iterdir()):
        tail = re.search(r'(-f\d+)?\.(\w+)$', f.name)
        shutil.copy(f, dest / f'article{tail.group(1) or ""}.{tail.group(2)}')
    # the XML names its figures by the package name; keep the names it uses
    xml = (dest / 'article.xml').read_text(encoding='utf-8')
    for f in sorted(built.glob('*.tif')):
        if f.name in xml:
            xml = xml.replace(f.name, 'article' + re.search(r'-f\d+\.tif$', f.name).group(0))
    (dest / 'article.xml').write_text(xml, encoding='utf-8', newline='\n')
    for name in ('validation.txt', 'fidelity.txt'):
        shutil.copy(out / name, dest / name)
    print((dest / 'validation.txt').read_text(encoding='utf-8')); print((dest / 'fidelity.txt').read_text(encoding='utf-8'))
