#!/bin/bash
# Assemble manuscript.tex from part files (tables embedded, since \input fails inside tabularx), then compile.
cd /home/claude/proj/paper_edit
python3 gen_tables.py
python3 - <<'P'
import re
t=open('part1.tex').read()+open('part2.tex').read()+open('part3.tex').read()
t=re.sub(r'\\input\{(tables/[a-z_]+\.tex)\}',lambda m:open(m.group(1)).read().rstrip('\n'),t)
open('manuscript.tex','w').write(t)
P
rm -f manuscript.aux manuscript.bbl
pdflatex -interaction=nonstopmode manuscript.tex >/tmp/l1.txt; bibtex manuscript >/tmp/b.txt; pdflatex -interaction=nonstopmode manuscript.tex >/tmp/l2.txt; pdflatex -interaction=nonstopmode manuscript.tex >/tmp/l3.txt
