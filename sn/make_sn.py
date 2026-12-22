"""Write the Springer Nature template version of this repository's paper.

The amsart file at the top of the repository is the master. This script reads it and writes
sn/<paper>_sn.tex for the class sn-jnl.cls (Springer Nature journal article template, December
2024): the same packages (without geometry and hyperref, which the class sets up itself), the
same theorem definitions, macros, body, appendices, declarations and bibliography, with the
template's front matter, appendices environment and back matter, and the master's numbering of
equations, figures and tables in the appendices. The appendices and the acknowledgements are
optional; a master without them gives a file without them. The generated file is never
edited by hand; edit the master and run this script again.

Usage, from the repository or from sn/:  python3 sn/make_sn.py
Then, in sn/:  pdflatex <paper>_sn.tex  (three times)
"""
import datetime
import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


def fail(msg):
    sys.exit("make_sn.py: " + msg)


def one(pattern, text, what, flags=0):
    found = re.findall(pattern, text, flags)
    if len(found) != 1:
        fail(f"expected one {what}, found {len(found)}")
    return found[0]


def cut(text, start, end, what):
    if text.count(start) != 1:
        fail(f"expected one start of {what}")
    i = text.index(start) + len(start)
    j = text.find(end, i)
    if j < 0:
        fail(f"no end of {what}")
    return text[i:j], text[j:]


masters = [p for p in glob.glob(os.path.join(REPO, "*.tex")) if not p.endswith("_sn.tex")]
if len(masters) != 1:
    fail(f"expected one .tex file at the top of the repository, found {len(masters)}")
master = masters[0]
name = os.path.splitext(os.path.basename(master))[0]
src = open(master, encoding="utf-8").read()

preamble, rest = src.split("\\begin{document}", 1)

# Front matter from the amsart preamble.
title = one(r"(?m)^(\\title(?:\[[^\]]*\])?\{.*\})\s*$", preamble, "\\title line")
author = one(r"(?m)^\\author\{([^}]*)\}\s*$", preamble, "\\author line")
address = one(r"(?m)^\\address\{(.*)\}\s*$", preamble, "\\address line")
email = one(r"(?m)^\\email\{([^}]*)\}\s*$", preamble, "\\email line")
msc = one(r"(?m)^\\subjclass\[2020\]\{(.*)\}\s*$", preamble, "\\subjclass line")
keywords = one(r"(?m)^\\keywords\{(.*)\}\s*$", preamble, "\\keywords line")

given, surname = author.rsplit(" ", 1)
# The class centres title lines with stretchable skips; \\ adds its own fill and pushes the line
# off centre, so a forced break in the title becomes \linebreak.
title = re.sub(r"\\\\\s*", r"\\linebreak ", title)
parts = [p.strip() for p in address.split(",")]
if len(parts) < 4:
    fail("the \\address line should read: institution, city, state, country")
orgname, city, state, country = ", ".join(parts[:-3]), parts[-3], parts[-2], parts[-1]
msc_codes = ", ".join(c.strip() for c in re.sub(r"Primary|Secondary", "", msc).replace(";", ",").split(",") if c.strip())

# Preamble lines kept as they are: packages, theorem definitions, macros, hyphenation.
dropped = (r"\\documentclass", r"\\usepackage(\[[^\]]*\])?\{geometry\}", r"\\usepackage(\[[^\]]*\])?\{hyperref\}",
           r"\\title", r"\\author", r"\\address", r"\\email", r"\\thanks", r"\\date", r"\\subjclass", r"\\keywords")
kept = [line for line in preamble.splitlines() if not any(re.match(p, line) for p in dropped)]
while kept and not kept[-1].strip():
    kept.pop()
hyper = one(r"\\usepackage\[([^\]]*)\]\{hyperref\}", preamble, "hyperref options")
kept_text = "\n".join(kept)
if "\\usepackage{amsmath,amssymb,amsthm}" not in kept_text:
    fail("expected \\usepackage{amsmath,amssymb,amsthm} in the master")

# The parts of the document: the body, then optionally the appendices and the acknowledgements,
# then the declarations and the bibliography.
APPENDIX, ACK, DECL = "\n\\appendix\n", "\n\\section*{Acknowledgements}", "\n\\section*{Statements and Declarations}"
abstract, rest = cut(rest, "\\begin{abstract}\n", "\n\\end{abstract}", "the abstract")
if rest.count(DECL) != 1:
    fail("expected one section of Statements and Declarations")
for mark, what in ((APPENDIX, "\\appendix"), (ACK, "section of Acknowledgements")):
    if rest.count(mark) > 1:
        fail(f"expected at most one {what}")
if rest.count("\\maketitle\n") != 1:
    fail("expected one \\maketitle")
i = rest.index("\\maketitle\n") + len("\\maketitle\n")
j = min(k for k in (rest.find(m, i) for m in (APPENDIX, ACK, DECL)) if k >= 0)
body, rest = rest[i:j], rest[j:]
appendices = acknowledgements = None
if rest.startswith(APPENDIX):
    stop = min(rest.find(m) for m in (ACK, DECL) if m in rest)
    appendices, rest = rest[len(APPENDIX):stop], rest[stop:]
if rest.startswith(ACK):
    stop = rest.find(DECL)
    acknowledgements, rest = rest[len(ACK):stop], rest[stop:]
    if not acknowledgements.startswith("\n"):
        fail("expected a line break after the Acknowledgements heading")
    acknowledgements = acknowledgements[1:]
if not rest.startswith(DECL):
    fail("expected the declarations after the body, the appendices and the acknowledgements")
k = rest.find("\\begin{thebibliography}")
if k < 0:
    fail("no bibliography")
declarations, rest = rest[:k], rest[k:]
bibliography, rest = cut(rest, "\\begin{thebibliography}", "\\end{thebibliography}", "the bibliography")
if rest.replace("\\end{thebibliography}", "").strip() != "\\end{document}":
    fail("unexpected text after the bibliography")

today = datetime.date.today().isoformat()
if appendices is None:
    counters = ""
    appendix_block = ""
else:
    counters = (
        "%% The class numbers equations, figures and tables in the appendices by the appendix letter;\n"
        "%% these counters keep the numbers of the master.\n"
        "\\newcounter{masterequation}\\newcounter{masterfigure}\\newcounter{mastertable}\n")
    appendix_block = (
        "\n\\setcounter{masterequation}{\\value{equation}}\\setcounter{masterfigure}{\\value{figure}}\\setcounter{mastertable}{\\value{table}}\n"
        "\\begin{appendices}\n"
        "\\setcounter{equation}{\\value{masterequation}}\\setcounter{figure}{\\value{masterfigure}}\\setcounter{table}{\\value{mastertable}}\n"
        "\\renewcommand{\\theequation}{\\arabic{equation}}\\renewcommand{\\thefigure}{\\arabic{figure}}\\renewcommand{\\thetable}{\\arabic{table}}\n"
        "\n" + appendices.strip() + "\n\n\\end{appendices}\n")
ack_block = "" if acknowledgements is None else "\n\\bmhead{Acknowledgements}\n" + acknowledgements.rstrip() + "\n"
out = f"""%% {name}_sn.tex: the Springer Nature template version of {name}.tex.
%% Generated by sn/make_sn.py from the master on {today}; do not edit by hand.
%% Build in sn/ with: pdflatex {name}_sn.tex (three times).
\\documentclass[pdflatex,sn-mathphys-num]{{sn-jnl}}
{kept_text.strip()}
\\hypersetup{{{hyper}}}
{counters}
\\begin{{document}}

{title}

\\author*[1]{{\\fnm{{{given}}} \\sur{{{surname}}}}}\\email{{{email}}}

\\affil*[1]{{\\orgname{{{orgname}}}, \\orgaddress{{\\city{{{city}}},~\\state{{{state}}},~\\country{{{country}}}}}}}

\\abstract{{{abstract.strip()}}}

\\keywords{{{keywords}}}

\\pacs[MSC Classification]{{{msc_codes}}}

\\maketitle
{body.rstrip()}
{appendix_block}
\\backmatter
{ack_block}
{declarations.strip()}

\\begin{{thebibliography}}{bibliography.rstrip()}
\\end{{thebibliography}}

\\end{{document}}
"""
target = os.path.join(HERE, f"{name}_sn.tex")
open(target, "w", encoding="utf-8").write(out)
print(f"wrote {os.path.relpath(target, REPO)} from {os.path.basename(master)}")
