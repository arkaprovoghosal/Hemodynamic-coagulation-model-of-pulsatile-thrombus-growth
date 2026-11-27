"""Typeset PDF of the manuscript (Times text and Times math via txfonts), from the assembled markdown."""
import re, sys, subprocess, os
src, out = sys.argv[1], sys.argv[2]
md = open(src).read()
# title block as raw LaTeX
i = md.index('[^corr]: Corresponding author.'); j = md.index('\n', i)
md = md[j + 1:]
md = re.sub(r'^::: \{custom-style="[^"]+"\}\n.*?\n:::\n', '', md, flags=re.M | re.S)
head = r'''```{=latex}
\begin{center}
{\LARGE\bfseries A Reduced-Order Coupled Haemodynamic--Coagulation Model\\[2pt] of Pulsatile Thrombus Growth\par}
\vspace{10pt}
{\large Arindam Phani$^{1}$, Subhayan Guha Thakurta$^{2}$, and Arkaprovo Ghosal$^{2,*}$\par}
\vspace{6pt}
{\small $^{1}$Department of Mechanical Engineering, University of Calgary, Calgary, Alberta, Canada\\
$^{2}$Data-Driven Innovation (DDI), Applied Research Division, Red Deer Polytechnic, Red Deer, Alberta, Canada\par}
\end{center}
{\renewcommand{\thefootnote}{\fnsymbol{footnote}}\footnotetext[1]{Corresponding author. Email: Arka.Ghosal@rdpolytech.ca}}
\vspace{6pt}
```

'''
md = head + md
# numbered display equations
md = re.sub(r'\$\$(.+?)\$\$\s*EQNUM(\d+)', lambda m: '$$%s\\tag{%s}$$' % (m.group(1), m.group(2)), md, flags=re.S)
assert 'EQNUM' not in md
md = md.replace('µ', '$\\mu$')
md = re.sub(r'doi:(\S+?)(?=\s|$)', lambda m: '\\url{doi:%s}' % m.group(1), md)
tmp = out.replace('.pdf', '.md'); open(tmp, 'w').write(md)
tex = out.replace('.pdf', '.tex')
subprocess.run(['pandoc', tmp, '-f', 'markdown+tex_math_dollars+raw_tex', '-s', '-o', tex,
                '-V', 'fontsize=12pt', '-V', 'geometry:margin=1in', '-V', 'linestretch=1.25', '-V', 'fontfamily=txfonts',
                '-V', 'colorlinks=true', '-V', 'linkcolor=black', '-V', 'urlcolor=black'], check=True)
t = open(tex).read()
t = t.replace(r'\usepackage{lmodern}', '')
t = t.replace(r'\begin{document}', r'''\usepackage{caption}\captionsetup{font=small,labelformat=empty}
\usepackage{float}\floatplacement{figure}{htbp}
\usepackage{titlesec}\titleformat*{\section}{\large\bfseries}\titleformat*{\subsection}{\normalsize\bfseries}
\usepackage{xurl}\allowdisplaybreaks\setlength{\emergencystretch}{3em}
\begin{document}''')
open(tex, 'w').write(t)
d = os.path.dirname(os.path.abspath(tex))
for _ in range(2):
    r = subprocess.run(['pdflatex', '-interaction=nonstopmode', '-halt-on-error', os.path.basename(tex)], cwd=d, capture_output=True, text=True)
if r.returncode:
    print(r.stdout[-3000:]); sys.exit(1)
print('ok', out)
