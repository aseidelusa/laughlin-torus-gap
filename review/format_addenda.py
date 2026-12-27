"""Render the Markdown addenda as LaTeX fragments. Requires Python 3.9+."""
from pathlib import Path
import re
def inline(x):
    x=x.replace('§',r'\S{}').replace('–','--').replace('−','-').replace('’',"'")
    x=re.sub(r'\*\*(.+?)\*\*',r'\\textbf{\\color{ink}\1}',x)
    x=x.replace('*Fermion Transfer*',r'\textit{Fermion Transfer}')
    x=re.sub(chr(96)+'([^'+chr(96)+']+)'+chr(96),r'\\path{\1}',x)
    return x
def build(src,dst,label):
    lines=Path(src+'.md').read_text().splitlines()
    out=[]
    tab=False
    code=False
    for line in lines:
        if line.startswith(chr(96)*3):
            out.append(r'\end{verbatim}' if code else r'\begin{verbatim}')
            code=not code
            continue
        if code:
            out.append(line)
            continue
        if line.startswith('|'):
            if not tab:
                cols=r'@{}lll@{}' if label=='cyl' else r'@{}rrrrr@{}'
                out.append(r'\begin{center}\begin{tabular}{'+cols+r'}\toprule')
                tab=True
            if line.startswith('|---') or line.startswith('|:'):
                out.append(r'\midrule')
            elif label=='spec' and line.startswith('| Lower'):
                out.append(r'Lower \(X_0\) & Lower \(Y_0\) & Tag lower bound & \(\|G_0-I\|\) upper bound & \(A\) upper bound\\')
            else:
                out.append(inline(line[1:-1].replace('|',' & '))+r'\\')
            continue
        if tab:
            out.append(r'\bottomrule\end{tabular}\end{center}')
            tab=False
        if line.startswith('# '):
            out.append(r'\folio{'+inline(line[2:])+r'}\label{'+label+'}')
        elif line.startswith('## '):
            out.append(r'\subsection*{'+inline(line[3:])+'}')
        elif line.startswith('### '):
            out.append(r'\subsubsection*{'+inline(line[4:])+'}')
        elif line.startswith('* '):
            out.append(r'\par\textcolor{teal}{\textbullet}\enspace '+inline(line[2:]))
        elif re.match('^[0-9][.] ',line):
            out.append(r'\par\textcolor{teal}{\textbf{'+line[:2]+r'}}\enspace '+inline(line[3:]))
        else:
            out.append(inline(line))
    Path(dst+'-review.tex').write_text('\n'.join(out)+'\n')
build('cylinder','cylinder','cyl')
build('spectator','spectator','spec')
build('strengthening','rate','extra')

