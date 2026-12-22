"""Prepare portable CQG sources, the single-entry arXiv upload and shared checks.

Run with Python 3.12 after building main.tex and supplement.tex with BibTeX.
All input paths are explicit. No credentials, local notes or review material
are needed, and nothing is submitted by this program.
"""
import argparse
import hashlib
from io import BytesIO
from pathlib import Path
import re
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
STAGE = ROOT / 'research/stage61'
DOCS = ('main', 'supplement')
CHECKS = ('checks.md', 'cutoffs.py', 'hemisphere.py', 'offsets.py', 'charges.py', 'shape.py')


def packed(files):
    """Stable names and timestamps for publication and subsequent comparisons."""
    out = BytesIO()
    with ZipFile(out, 'w') as z:
        for name, data in sorted(files.items()):
            if Path(name).is_absolute() or '..' in Path(name).parts:
                raise ValueError(name)
            item = ZipInfo(name)
            item.external_attr = 0o100644 << 16
            z.writestr(item, data, compress_type=ZIP_DEFLATED, compresslevel=9)
    return out.getvalue()


def journal_sources(build):
    files = {'references.bib': (HERE/'references.bib').read_bytes()}
    for stem in DOCS:
        tex = (HERE/(stem+'.tex')).read_text()
        folders = re.findall(r'\{(\.\./research/stage\d+/figures/)\}', tex)
        for name in re.findall(r'\\includegraphics(?:\[.*?\])?\{([^}]+)\}', tex):
            # Search in TeX order. Two historical figures share a filename.
            src = next(HERE/d/name for d in folders if (HERE/d/name).is_file())
            files['figures/'+name] = src.read_bytes()
        for inc in re.findall(r'\\input\{([^}]+)\}', tex):
            files[inc+'.tex'] = (HERE/(inc+'.tex')).read_bytes()
        tex = re.sub(r'(?m)^\\graphicspath.*$', lambda _: r'\graphicspath{{figures/}}', tex)
        files[stem+'.tex'] = tex.encode()
        files[stem+'.bbl'] = (build/(stem+'.bbl')).read_bytes()
    return files


def namespace_sm(text):
    """Keep supplementary citations and cross-references local in the combined PDF."""
    def prefix(match):
        keys = ','.join('sm:'+k.strip() for k in match[2].split(','))
        return match[1] + keys + '}'
    return re.sub(r'(\\(?:label|ref|eqref|cite|bibitem)\{)([^}]+)\}', prefix, text)


def arxiv_sources(files, checks):
    # Use a single root document. Inline both BibTeX lists, so the arXiv build
    # uses pdfLaTeX alone. Retain independent SM numbering and PDF anchors.
    result = {k: v for k, v in files.items() if k.startswith('figures/')}
    for name, data in files.items():
        if name.endswith('.tex') and name != 'main.tex':
            result[name] = namespace_sm(data.decode()).encode()

    def with_references(text, stem):
        bib = files[stem+'.bbl'].decode().strip()
        if stem == 'supplement':
            bib = namespace_sm(bib)
        if text.count(r'\bibliographystyle') != 1:
            raise ValueError('Check the bibliography of '+stem)
        return text.split(r'\bibliographystyle')[0] + bib + '\n'

    article = with_references(files['main.tex'].decode(), 'main')
    body = result['supplement.tex'].decode().split(r'\begin{document}')[1]
    result['supplement.tex'] = with_references(body, 'supplement').encode()
    article += r'''
\clearpage
\pdfbookmark[0]{Supplementary material}{kerr-supplement}
\linespread{1}\selectfont
\setcounter{section}{0}
\setcounter{equation}{0}
\setcounter{figure}{0}
\setcounter{table}{0}
\renewcommand{\theHsection}{sm.\arabic{section}}
\renewcommand{\theHequation}{sm.\theHsection.\arabic{equation}}
\renewcommand{\theHfigure}{sm.\arabic{figure}}
\renewcommand{\theHtable}{sm.\arabic{table}}
\input{supplement}
\end{document}
'''
    result['main.tex'] = article.encode()
    result['anc/additional-checks.zip'] = checks
    return result


def make(build, output):
    checks = packed({'research/stage61/'+name: (STAGE/name).read_bytes() for name in CHECKS})
    cqg = journal_sources(build)
    packages = {'additional-checks.zip': checks,
                'kerr-cqg-source.zip': packed(cqg),
                'kerr-arxiv.zip': packed(arxiv_sources(cqg, checks))}
    output.mkdir(parents=True, exist_ok=True)
    sums = []
    for name, data in sorted(packages.items()):
        (output/name).write_bytes(data)
        sums.append(f'{hashlib.sha256(data).hexdigest()}  {name}\n')
    (output/'SHA256SUMS').write_text(''.join(sums))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', type=Path, required=True, help='Directory with both compiled .bbl files')
    parser.add_argument('--output', type=Path, default=HERE/'submission')
    args = parser.parse_args()
    make(args.build, args.output)
