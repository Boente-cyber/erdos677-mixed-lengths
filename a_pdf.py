#!/usr/bin/env python3
"""Convierte el .tex a PDF sin LaTeX: preprocesa citas/referencias, pandoc (MathML) y Chrome headless."""
import re, subprocess, sys, os
d=os.path.dirname(os.path.abspath(__file__)); base=os.path.join(d, sys.argv[1] if len(sys.argv)>1 else 'erdos677_longitudes_distintas')
s=open(base+'.tex').read()
keys=re.findall(r'\\bibitem\{([^}]*)\}', s); num={k:i+1 for i,k in enumerate(keys)}
s=re.sub(r'\\bibitem\{([^}]*)\}', lambda m: '\n\n[%d] '%num[m.group(1)], s)
s=s.replace(r'\begin{thebibliography}{99}', r'\section*{References}').replace(r'\end{thebibliography}', '')
def cite(m):
    opt=m.group(1); ks=[num[k.strip()] for k in m.group(2).split(',')]
    return '[' + ', '.join(map(str,ks)) + (', '+opt if opt else '') + ']'
s=re.sub(r'\\cite(?:\[([^\]]*)\])?\{([^}]*)\}', cite, s)
labs=re.findall(r'\\label\{(eq:[^}]*)\}', s); en={k:i+1 for i,k in enumerate(labs)}
s=re.sub(r'\\label\{(eq:[^}]*)\}', lambda m: r'\tag{%d}'%en[m.group(1)], s)
s=re.sub(r'\\eqref\{(eq:[^}]*)\}', lambda m: '(%d)'%en[m.group(1)], s)
s=s.replace(r'\qed', r'$\square$').replace(r'\operatorname{Im}', r'\mathrm{Im}\,').replace(r'\Bigl\{', r'\left\{').replace(r'\Bigr\}', r'\right\}')
open('/tmp/art_pp.tex','w').write(s)
subprocess.run(['pandoc','/tmp/art_pp.tex','-s','--mathml','--number-sections','--css',os.path.join(d,'style.css'),'--embed-resources','-o','/tmp/art.html'],check=True)
subprocess.run(['google-chrome','--headless','--no-sandbox','--disable-gpu','--no-pdf-header-footer','--print-to-pdf='+base+'.pdf','file:///tmp/art.html'],check=True,stderr=subprocess.DEVNULL)
print('ok', base+'.pdf')
