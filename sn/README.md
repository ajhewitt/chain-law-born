# Springer Nature template version

`chain_law_born_rule_sn.tex` is the paper in the Springer Nature journal article template, for journal submission. It is generated from the source `../chain_law_born_rule.tex` by `make_sn.py` and is not edited by hand. After a change to the source, run, from the repository,

```
python3 -I -B sn/make_sn.py
```

and build in this folder with `pdflatex chain_law_born_rule_sn.tex`, three times.

The script keeps the source's packages (apart from `geometry` and `hyperref`, which the class sets up), its theorem definitions, macros, body, declarations and bibliography, and the number of every theorem, lemma, equation and table. It changes only the front matter (author, affiliation, abstract, keywords, MSC) and the back matter (declarations) to the template's form. It is the script of the companion papers' repositories, extended so that a paper without appendices or acknowledgements, like this one, needs no change; on the companion papers it writes the same files as before.

`sn-jnl.cls` is from Springer Nature's journal article template package of December 2024, unmodified (SHA-256 `36d0c3273a59d48dc6a9c7b080dfa1ec50dc10229d8751568d1f2e490ffa5ecc`; its `\ProvidesClass` line still reads 2019/11/18 v0.1). It is distributed under the LaTeX Project Public License, version 1.3c or later, and is not covered by this repository's licence. No bibliography style (`.bst`) file is needed, as the bibliography is written out in the paper.

For a submission, upload `chain_law_born_rule_sn.tex`, `sn-jnl.cls` and `chain_law_born_rule_sn.pdf` side by side, without folders.
