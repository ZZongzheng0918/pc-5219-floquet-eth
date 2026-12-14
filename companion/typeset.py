"""Build a print copy from the two notes using pdfLaTeX, reportlab and pypdf."""
from pathlib import Path
from io import BytesIO
import re
import subprocess
import tempfile
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from pypdf import PdfReader, PdfWriter

ROOT = Path(__file__).resolve().parent
TMP = ROOT/'tmp'/'pdfs'
OUT = ROOT/'output'/'pdf'
TMP.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

head = r"""\documentclass[11pt,a4paper]{article}
\usepackage[utf8]{inputenc}
\usepackage{amsmath,amssymb,xcolor}
\usepackage[left=25mm,right=25mm,top=24mm,bottom=24mm]{geometry}
\definecolor{teal}{HTML}{00695F}
\definecolor{ink}{HTML}{142C44}
\usepackage[colorlinks,urlcolor=teal,linkcolor=ink]{hyperref}
\providecommand{\tightlist}{\setlength{\itemsep}{1pt}\setlength{\parskip}{1pt}}
\setlength{\parindent}{0pt}
\setlength{\parskip}{5.5pt plus 1pt minus 1pt}
\setlength{\emergencystretch}{2.0em}
\setcounter{secnumdepth}{0}
\pagestyle{empty}
\raggedbottom
\widowpenalty=10000
\clubpenalty=10000
\begin{document}
{\color{ink}\sffamily\bfseries\fontsize{21}{25}\selectfont
Decay on a moving strip and the absence\\
of conserved few-body operators\par}
\smallskip
"""

def page_marks(w, h, i, n):
    f = BytesIO()
    page = Canvas(f, pagesize=(w, h))
    page.setStrokeColor(HexColor('#BBCFCE'))
    page.setLineWidth(.65)
    page.line(71, h-51, w-71, h-51)
    page.line(71, 52, w-71, 52)
    page.setFillColor(HexColor('#00695F'))
    page.setFont('Helvetica-Bold', 9)
    page.drawString(71, h-42, 'PC-5219    /    QUANTUM THERMALIZATION')
    page.setFillColor(HexColor('#455B6B'))
    page.setFont('Helvetica', 9)
    page.drawRightString(w-71, h-42, 'RESEARCH DRAFT')
    page.drawString(71, 36, 'Whole-space estimates    /    Partial results')
    page.setFont('Helvetica-Bold', 9)
    page.drawRightString(w-71, 36, f'{i:02d}   /   {n:02d}')
    page.save()
    return PdfReader(f).pages[0]


def main():
    def note(f):
        return (ROOT/f).read_text(encoding='utf8').split('\n',1)[1]
    src='\n\n'.join(note(f) for f in ['flow.md','sparse.md','mixed.md'])
    def table(m):
        rows=[l.strip(' |').split('|') for l in m[0].strip().splitlines()]
        small=len(rows[0][0])>6
        start=r'\begin{center}\small\begin{tabular}{lrrr}\hline' if small else r'\begin{center}\begin{tabular}{cccc}\hline'
        return start+'\n'+'\n'.join(' & '.join(x.strip() for x in cols)+r'\\'+(r'\hline' if j==0 else '') for j,cols in enumerate(rows) if j!=1)+'\n'+r'\hline\end{tabular}\end{center}'+'\n'
    src=re.sub(r'(?m)(?:^\|[^\n]*\|\n){2,}',table,src)
    src=src.replace('Hölder',r'H\"older')
    def code(m):
        return r'\texttt{'+m[1].replace('_',r'\_')+'}'
    src=re.sub(r'\[([^\]\n]+)\]\((?!https:)[^)]+\)',code,src)
    src=re.sub(r'\x60([^\x60\n]+)\x60',code,src)
    src = src.replace('’', "'").replace('–', '-').replace('—', '-').replace('§', r'\S{}')
    # Only the headings, emphasis, links and lists used in this math manuscript.
    def link(m):
        return r'\href{'+m[2].replace('#',r'\#')+'}{'+m[1]+'}'
    body = re.sub(r'\[([^\]\n]+)\]\((https://[^)]+)\)', link, src)
    body = re.sub(r'\*\*([^*\n]+)\*\*', lambda m:r'\textbf{'+m[1]+'}', body)
    body = re.sub(r'\*([a-zA-Z ]+)\*', lambda m:r'\emph{'+m[1]+'}', body)
    body = re.sub(r'^### (.*)$', lambda m:r'\subsection*{\color{teal}\sffamily '+m[1]+'}', body, flags=re.M)
    body = re.sub(r'^## (.*)$', lambda m:r'\section*{\color{ink}\sffamily '+m[1]+'}', body, flags=re.M)
    body = re.sub(r'^([1-4])\. ', lambda m:r'\textbf{'+m[1]+'.} ', body, flags=re.M)
    body = body.replace('\n\\textbf{4.}', '\n\n\\textbf{4.}').replace('\n\\textbf{2.}', '\n\n\\textbf{2.}').replace('\n\\textbf{3.}', '\n\n\\textbf{3.}')
    body = re.sub(r'\$\$(.*?)\$\$', lambda m:r'\['+m[1]+r'\]', body, flags=re.S)
    body = body.replace('é', r"\'e").replace('á',r"\'a").replace('ó',r"\'o")
    with tempfile.TemporaryDirectory(dir=TMP) as folder:
        site = Path(folder)
        body=body.replace(r'\section*{\color{ink}\sffamily 10.',r'\clearpage\section*{\color{ink}\sffamily 10.')
        tex = head+body+'\n\\end{document}\n'
        (site/'text.tex').write_text(tex, encoding='utf8')
        res = subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error',
                             '-no-shell-escape','text.tex'], cwd=site, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT)
        info = res.stdout.decode('utf8', errors='replace')
        if res.returncode:
            print(info[-1700:])
            raise RuntimeError("Typesetting failed")
        for m in re.finditer(r'Overfull[^\n]*\n[^\n]*|Missing character:[^\n]*', info):
            print(m.group(0))
        pages = PdfReader(BytesIO((site/'text.pdf').read_bytes())).pages
        out = PdfWriter()
        out.add_metadata({'/Title':'Decay on a moving strip and the absence of conserved few-body operators',
                          '/Subject':'PC-5219 | Research draft'})
        for i, p in enumerate(pages, 1):
            p.merge_page(page_marks(float(p.mediabox.width),float(p.mediabox.height),i,len(pages)))
            out.add_page(p)
        dest = OUT/'PC-5219-flow.pdf'
        out.write(str(dest))
        validate = PdfReader(str(dest))
        for i, p in enumerate(validate.pages, 1):
            lines = p.extract_text().splitlines()
            print(i, len(lines), ascii(lines[0][:56]), '|', ascii(lines[-5][:40]))
        print('PDF built, pages', len(validate.pages))

if __name__ == '__main__':
    main()
