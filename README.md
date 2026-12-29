# How fast can a nearly uniform chain pass a pulse?

[20-page note](proof.pdf) · [Markdown source](proof.md) · [Checks and limitations](audit.md) · [Selected technical records](development.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions of 50% each.

Start a free chain from rest with only the first mass moving. We ask whether the entire velocity pulse can reach the last mass in time proportional to the number of masses while keeping every mass and spring constant within a prescribed tolerance of one. For fixed tolerance the bounds in the note leave a factor of order $(\log n)^2$ between them.

Sections 1–2 discuss the frequency rule and the inverse problem. Sections 3–5 give the rounding construction and uniform stability estimates. Section 6 gives finite designs, a method for exact time optimization and two exhaustive calculations for small chains. Section 7 lists related work and explains the unresolved quantifier over all lengths.

## Running the checks

Run in this folder with Python 3.12.3 and python-flint 0.9.0. Regenerating trial lists also used NumPy 2.5.5 and SciPy 1.18.1.

~~~sh
python -B algebra.py
python -B verify.py
python -B independent.py
python -B first.py
python -B second.py
~~~

- [algebra.py](algebra.py) checks the identities in (8), (11), (13) and the projection comparison by exact arithmetic. See [algebra.txt](algebra.txt).
- [verify.py](verify.py) uses [nodes.jsonl](nodes.jsonl) for the 259 designs of (14). It verifies the integers, reconstructs the parameters with real ball arithmetic and checks all tolerance bounds. The decimal ranges in [verified.txt](verified.txt) are for display.
- [independent.py](independent.py) evaluates exact moment determinants for the first 15 designs and performs a separate forward calculation for eight sizes up to 1025. See [independent.txt](independent.txt).
- [first.py](first.py) and [second.py](second.py) calculate the six minima at ten percent tolerance by independent enumeration and reconstruction. See [first.txt](first.txt) and [second.txt](second.txt). Each output row gives the length, the exact square of the best time divided by $\pi^2$, all winning lists including the zero node, the number tested and the first excluded last entry.

The following optional commands compute one minimum and generate trial lists.

~~~sh
python -B first.py 5 1/10
python -B generate.py
~~~

The exact search can grow very rapidly with length or shrinking tolerance. The [generator](generate.py) writes trial.jsonl and leaves the checked inputs unchanged. The generator uses floating-point eigenvalues. The verification depends only on the supplied integers. A common mass scale is given in millionths and frequencies are the integer entries divided by $8n$. In the verifier, recover(row) returns intervals for each mass and spring constant.

Build the note with Pandoc, TeX Live and the supplied [layout](layout.tex).

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~
