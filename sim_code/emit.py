"""LaTeX wrappers shared by all generators."""

def panel(tex, letter=None, scale_note=None):
    s = ''
    if letter:
        s += '\\noindent{\\footnotesize(\\textbf{%s})}\\par\\vspace{1pt}\n' % letter
    s += '\\fitcirc{\\footnotesize %s}\\par\\vspace{5pt}\n' % tex
    return s

def figure(panels, caption, label, pos='!htbp'):
    """panels: list of (letter or None, quantikz string)"""
    body = ''.join(panel(t, l) for l, t in panels)
    return ('\\begin{figure}[%s]\n\\centering\n\\begingroup\\color{red}\n%s\\endgroup\n'
            '\\caption{\\rev{%s}}\\label{%s}\n\\end{figure}\n' % (pos, body, caption, label))

PREAMBLE = r'''
% ---- helpers for the circuit figures (new_circuits layer) -----------------
\newsavebox{\circbox}
\providecommand{\fitcirc}[1]{}
\renewcommand{\fitcirc}[1]{{\sbox{\circbox}{#1}\ifdim\wd\circbox>\linewidth
  \resizebox{\linewidth}{!}{\usebox{\circbox}}\else\usebox{\circbox}\fi}}
'''
