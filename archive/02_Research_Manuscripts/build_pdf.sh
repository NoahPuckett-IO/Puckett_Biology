#!/bin/sh
# Builds the PDF of each manuscript from its Markdown source. Needs pandoc, xelatex and the DejaVu fonts.
set -e; cd "$(dirname "$0")"
H="$(mktemp --suffix=.tex)"; cat > "$H" <<'T'
\usepackage{float}\let\origfigure\figure\let\endorigfigure\endfigure\renewenvironment{figure}[1][]{\origfigure[H]}{\endorigfigure}
\usepackage{etoolbox}\AtBeginEnvironment{longtable}{\footnotesize}\setlength{\emergencystretch}{3em}
\usepackage{titlesec}\titleformat{\section}{\large\bfseries}{}{0pt}{}\titleformat{\subsection}{\normalsize\bfseries}{}{0pt}{}
T
for f in A_*.md B_*.md ../04_Mathematical_Theory/THEOREMS.md ../04_Mathematical_Theory/FRAMEWORK.md; do
  o="$(cd "$(dirname "$f")" && pwd)/$(basename "${f%.md}").pdf"; t="$(sed -n '1s/^# //p' "$f")"
  sed '1d; s/!\[[^]]*\]/![]/' "$f" | pandoc -f markdown-implicit_figures-superscript-subscript --shift-heading-level-by=-1 -M title="$t" --pdf-engine=xelatex -H "$H" -V mainfont="DejaVu Serif" -V monofont="DejaVu Sans Mono" -V fontsize=10pt -V geometry:a4paper,margin=2.2cm -V colorlinks=true -V urlcolor=blue -o "$o"
  echo "$o"
done
# final manuscript: PDF and Word
f=FINAL_MANUSCRIPT.md; t="$(sed -n '1s/^# //p' "$f")"
sed '1d; s/!\[[^]]*\]/![]/' "$f" | pandoc -f markdown-implicit_figures-superscript-subscript --resource-path=. --shift-heading-level-by=-1 -M title="$t" --pdf-engine=xelatex -H "$H" -V mainfont="DejaVu Serif" -V monofont="DejaVu Sans Mono" -V fontsize=10pt -V geometry:a4paper,margin=2.2cm -V colorlinks=true -V urlcolor=blue -o FINAL_MANUSCRIPT.pdf
sed '1d' "$f" | pandoc -f markdown-superscript-subscript --resource-path=. --shift-heading-level-by=-1 -M title="$t" -o FINAL_MANUSCRIPT.docx
echo FINAL_MANUSCRIPT.pdf FINAL_MANUSCRIPT.docx
