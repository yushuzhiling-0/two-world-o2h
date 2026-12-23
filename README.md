# Sharp Two-World One-Way-to-Hiding in the Quantum Random Oracle Model

**[Read the preprint](paper.pdf)** · [LaTeX source](main.tex) · [Numerical checks](checks/README.md)

**Yulin Zhou** · [ORCID 0009-0007-7676-7901](https://orcid.org/0009-0007-7676-7901)

Preprint v0.4 · 23 December 2026

A reduction can run one reference circuit. Two altered circuits differ from
it only on a shared set of scored addresses at each query layer. How much
of their distinguishing gap can the reduction recover by returning a
single time and address, without testing membership in that set?

## Main result

Let $D$ denote the raw difference in acceptance probabilities in absolute
value. Theorem 2.1 gives weights on the forward and reflected measurements
of the reference circuit. For their weighted hit probability $h_L$,

$$
D \le L_q h_L,\qquad L_q=\cot x+(4q-2)\cot\omega,\qquad
\lim_{q\to\infty}\frac{L_q}{q^2}=\frac{16}{\pi}.
$$

Here $x=\arcsin(\sin(\omega)/2)$ and
$x+(q-\tfrac12)\omega=\pi/4$ with $0<\omega<\pi/2$.
The extractor uses one input copy and at most $2q-1$ reference query
layers, including inverse layers. For a fair hidden bit the centered
advantage is $D/2$.

The coefficient is sharp for every fixed $q$ in the block-preserving
unitary model as the hit probability tends to zero. The matching family
uses layer-dependent rotations. Under the same per-branch budget, standard
XOR queries have a strictly smaller coefficient for every fixed $q$
(Proposition 4.1). Their exact coefficient and its asymptotic ratio to
$q^2$ remain open.

## Relation to earlier work

[Section 12 of Anthropic's note 103](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000103-o2h-constant-loss/tex/measured.tex#L24-L100)
already gives extraction without membership queries in the three-oracle
experiment. Corollary 12.5 implies $8q^2g$ for serial queries if each
branch has hit probability at most $g$. The present paper optimizes a
scalar comparison implicit in its Lemma 12.3, recovers explicit sampling
weights and proves attainability in the larger block-unitary model.

Version 0.4 updates the byline and leaves the results unchanged.
The paper documents that correspondence, separates the XOR case, and
adds comparisons with discrete Wirtinger inequalities and polynomial
interpolation for independent random tables.

## Reading guide

| Sections | Question |
| --- | --- |
| [2](sections/model.tex), [3](sections/linear.tex), [4](sections/sharpness.tex) | Which measurements are available, what are their weights, and why is the coefficient sharp? |
| [5](sections/plane.tex) | How does a balanced error event give a nonlinear bound? How does the same calculation apply to rare events? |
| [6](sections/advice.tex) | What can be proved for correlated salts and quantum advice with fresh labels and no openings? |
| [7](sections/paired-fo.tex) | Which terms change in the paired Fujisaki–Okamoto experiment, and what must the reversible reduction simulate? |
| [8–9](sections/switching.tex) | How do independent table switches and fixed-rate blinding fit the comparison? What remains open? |

The access model and the two main security applications build on
[Yuta Agawa's reference-only O2H paper](https://doi.org/10.33774/coe-2026-vgrn6).
The [bibliography](references.tex) links the other sources.
The linear and nonlinear estimates have different extraction
weights. With a common bound $g$ on all branches one can take their
minimum. The nonlinear estimate uses $C_q=2q\cot(\pi/(8q))$.

## Build and check

Run these commands from the repository root with a full TeX Live
installation. The bibliography is included in the source. Two passes
resolve the references.

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=paper main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=paper main.tex
```

The build was tested with TeX Live 2025. The byline is controlled in
[authors.tex](authors.tex), which also sets the PDF author metadata.

To reproduce Table 1 and run the deterministic numerical checks, use
Python 3 with NumPy installed.

```sh
python checks/check.py
```

See [checks/README.md](checks/README.md) for the test scope and tolerances.
The checks run offline. They test finite examples and do not constitute
formal verification.

## Status

This is a research draft. AI assistance was used in deriving and checking
the arguments, preparing the text, and writing the numerical tests.
The manuscript has not been peer reviewed. No license is specified for
this edition.
