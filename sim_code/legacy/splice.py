# PROVENANCE ONLY - not runnable from this repository.
# One-off script that inserted the circuit layer into an earlier manuscript file
# (main_with_new_figures.tex), which is not part of this repository. Kept unchanged below for the audit trail.
import re
s=open('main_with_new_figures.tex').read()
def ins_after(s, anchor, text):
    assert s.count(anchor)==1, anchor
    return s.replace(anchor, anchor+text)
def ins_before(s, anchor, text):
    assert s.count(anchor)==1, anchor
    return s.replace(anchor, text+anchor)
s=ins_after(s,"\\newenvironment{redblock}{\\par\\begingroup\\color{red}}{\\par\\endgroup}","\n\\input{circuits/preamble}")
a="\\label{fig:shorcirc}\n\\end{figure}\n"
s=ins_after(s,a,"\n\\input{circuits/qec}\n")
a="%-----------------------------------------------------------------\n\\subsection{Grover's Algorithm}"
s=ins_before(s,a,"\\input{circuits/shor}\n\n")
a="%-----------------------------------------------------------------\n\\subsection{Impact of Quantum Algorithms on Cryptography}"
s=ins_before(s,a,"\\input{circuits/grover}\n\n")
lines=s.split("\n"); idx=[k for k,l in enumerate(lines) if l.startswith("\\caption") and "label{alg:bb84}" in l][0]
k=idx
while lines[k].strip()!="\\end{algorithm}": k+=1
lines.insert(k+1,"\n\\input{circuits/qkd}")
s="\n".join(lines)
a=None
s=ins_before(s,"\\input{new_figures}","\\input{circuits/table}\n\n")
bib="""
\\bibitem{r148} Draper, T.G. Addition on a Quantum Computer. \\textit{arXiv} \\textbf{2000}, arXiv:quant-ph/0008033.
\\bibitem{r149} Cuccaro, S.A.; Draper, T.G.; Kutin, S.A.; Moulton, D.P. A New Quantum Ripple-Carry Addition Circuit. \\textit{arXiv} \\textbf{2004}, arXiv:quant-ph/0410184.
\\bibitem{r150} Steane, A.M. Multiple-Particle Interference and Quantum Error Correction. \\textit{Proc. R. Soc. Lond. A} \\textbf{1996}, \\textit{452}, 2551--2577.
\\bibitem{r151} Steane, A.M. Active Stabilization, Quantum Computation, and Quantum State Synthesis. \\textit{Phys. Rev. Lett.} \\textbf{1997}, \\textit{78}, 2252--2255.
\\bibitem{r152} Ekert, A.K. Quantum Cryptography Based on Bell's Theorem. \\textit{Phys. Rev. Lett.} \\textbf{1991}, \\textit{67}, 661--663.
\\bibitem{r153} Clauser, J.F.; Horne, M.A.; Shimony, A.; Holt, R.A. Proposed Experiment to Test Local Hidden-Variable Theories. \\textit{Phys. Rev. Lett.} \\textbf{1969}, \\textit{23}, 880--884.
\\bibitem{r154} Amy, M.; Maslov, D.; Mosca, M.; Roetteler, M. A Meet-in-the-Middle Algorithm for Fast Synthesis of Depth-Optimal Quantum Circuits. \\textit{IEEE Trans. Comput.-Aided Des. Integr. Circuits Syst.} \\textbf{2013}, \\textit{32}, 818--830.
\\bibitem{r155} Tomita, Y.; Svore, K.M. Low-Distance Surface Codes under Realistic Quantum Noise. \\textit{Phys. Rev. A} \\textbf{2014}, \\textit{90}, 062320.
\\bibitem{r156} Mermin, N.D. Extreme Quantum Entanglement in a Superposition of Macroscopically Distinct States. \\textit{Phys. Rev. Lett.} \\textbf{1990}, \\textit{65}, 1838--1840.
"""
m=re.search(r"\\bibitem\{r147\}[^\n]*\n",s)
s=s[:m.end()]+bib+s[m.end():]
open('main_with_new_circuits.tex','w').write(s)
