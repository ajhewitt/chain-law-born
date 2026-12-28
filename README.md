# The Born rule without probabilities

Alastair Hewitt (antÉ – Institute for Research in Anticipatory Systems), version 1.1, in preparation.

This repository holds the paper and the script that accompanies it:

- `chain_law_born_rule.tex`: the LaTeX source, a single file in the class `amsart` with no external figures;
- `chain_law_born_rule.pdf`: the compiled paper;
- `anc/`: the ancillary script and its recorded runs; `anc/README.txt` says what the script checks, maps the statements of the paper to it, and gives the commands;
- `sn/`: the same paper in the Springer Nature journal template, generated from the source by `sn/make_sn.py`; `sn/README.md` explains how.

Suppose that a system was in a state x and is then found in a state y. For some states z a test in between could only have had the answer yes, because after a no the system could not have been found in y. Call such states implied between x and y. An observer ranks sequences of tests by plausibility, without numbers. On a Hilbert space of dimension at least three, two rules give the order of the Born rule. A test whose answer could not have been no makes no difference, and a further yes at the end costs. Then the outcome or sequence with the greater Born probability is the more plausible. A third rule, that an advantage is worth some detour, leaves only the Born ranking. Neither probabilities nor additivity are assumed. With numbers, the rule on implied states is the chain law, and numbers below one that obey it are a power of the Born probability. Implied states also determine amplitudes: in dimension at least four, two sequences with the same ends have the same amplitude exactly when one turns into the other by inserting and deleting implied states. They are complex exactly when round trips can always be exchanged but not always reversed. The Hilbert space need not be assumed either. If the answer no always leaves a state, possible steps link any two states, and four states exclude one another, three more rules, one of them Archimedean, give it back, over the real, complex or quaternionic numbers.

The paper builds on *Transition probabilities with the chain law fix the scalars of a Hermitian space*, version 2.2 ([ajhewitt/chain-law-hermitian](https://github.com/ajhewitt/chain-law-hermitian), [doi:10.5281/zenodo.25033266](https://doi.org/10.5281/zenodo.25033266)), *Transition probabilities on orthocomplemented projective planes*, version 2.2 ([ajhewitt/chain-law-planes](https://github.com/ajhewitt/chain-law-planes), [doi:10.5281/zenodo.25033319](https://doi.org/10.5281/zenodo.25033319)), and *A trichotomy for the chain law on orthocomplemented projective planes*, version 1.0 ([ajhewitt/chain-law-trichotomy](https://github.com/ajhewitt/chain-law-trichotomy), [doi:10.5281/zenodo.25506379](https://doi.org/10.5281/zenodo.25506379)), and cites them by the numbers of those versions.

## Running the check

The script checks the identities that the proofs use and the examples of the paper; it does not test the proofs. It needs Python 3 and only the standard library, and all arithmetic is exact:

```
cd anc
python3 -I -B born_rule_check.py
python3 -I -B born_rule_check.py --mutate
```

The script ends by reporting whether its checks passed, and `anc/born_rule_check_run.txt` holds the recorded runs.

## Building the PDF

Run `pdflatex chain_law_born_rule.tex` three times, for the references. The source uses the class `amsart` and the packages `fontenc`, `inputenc`, `lmodern`, `amsmath`, `amssymb`, `amsthm`, `booktabs`, `tikz`, `geometry` and `hyperref`, all part of the standard LaTeX distributions.

## Versions

This is version 1.1, in preparation; the current release is version 1.0. [`CHANGES.md`](CHANGES.md) lists the changes between versions. Each release is archived on Zenodo.

## Licence

The paper and the script are licensed under the [Creative Commons Attribution 4.0 International licence](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0); see [`LICENSE.md`](LICENSE.md).

The class file `sn/sn-jnl.cls` is Springer Nature's and is distributed under the LaTeX Project Public License 1.3c; it is not covered by this licence.

## Contact

Alastair Hewitt, hewitt@ante.institute, ORCID [0009-0005-0373-993X](https://orcid.org/0009-0005-0373-993X).
