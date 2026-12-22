"""Build the PDF from the Markdown manuscript. Needs pandoc, XeLaTeX with xeCJK, SimSun, Microsoft YaHei, Cambria."""
from pathlib import Path
import subprocess
NAME = 'translative-tetrahedron-packing'
D = Path(__file__).resolve().parent
T = D/'tmp'
T.mkdir(exist_ok=True)
(T/'head.tex').write_text(r"""\usepackage{xeCJK,fancyhdr}
\setCJKmainfont{SimSun}[BoldFont=Microsoft YaHei,ItalicFont=KaiTi]
\setCJKsansfont{Microsoft YaHei}
\setCJKmonofont{SimSun}
\pagestyle{fancy}\fancyhf{}
\fancyhead[L]{\small Densest translative packings of tetrahedra and cuboctahedra}\fancyhead[R]{\small Preprint, 22 December 2026}
\fancyfoot[C]{\thepage}
\setlength{\headheight}{15pt}\emergencystretch=4em\raggedbottom\allowdisplaybreaks
\AtBeginDocument{\hypersetup{pdfauthor={Shuo Zhang},pdftitle={The densest translative packings of tetrahedra and cuboctahedra}}}
""", 'utf-8')
subprocess.run(['pandoc', str(D.parent/'manuscript'/f'{NAME}.md'), '-s', '-o', str(T/f'{NAME}.tex'),
                '-f', 'markdown-auto_identifiers+tex_math_dollars+lists_without_preceding_blankline',
                '-H', str(T/'head.tex'), '-V', 'documentclass=article', '-V', 'fontsize=11pt', '-V', 'papersize=a4',
                '-V', 'geometry=margin=23mm', '-V', 'linestretch=1.15', '-V', 'colorlinks=true',
                '-V', 'linkcolor=teal', '-V', 'urlcolor=teal'], check=True)
for _ in range(2):
    subprocess.run(['xelatex', '-no-shell-escape', '-interaction=nonstopmode', '-halt-on-error', f'{NAME}.tex'],
                   cwd=T, check=True, stdout=subprocess.DEVNULL)
(D/f'{NAME}.pdf').write_bytes((T/f'{NAME}.pdf').read_bytes())
