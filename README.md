# The metric cost of flattening Berry curvature

[Research note](proof.pdf) · [source](proof.md) · [geometry](levels.svg) · [development and tests](log.md)

For a periodic two-band model with Chern number one on the square torus, let the relative variance of Berry curvature be at most ε. The note bounds the least integrated quantum metric trace divided by log(1/ε) in the limit, between π/729 and 2+√3. It does not determine the sharp coefficient or establish convergence. The upper bound uses inward levels of a fundamental hexagon.

## Reproduce the checks

Tested with Python 3.12.3 on Linux.

```sh
python3 -m pip install python-flint==0.9.0 mpmath==1.3.0
sh run.sh
```

Compare with [output.txt](output.txt). Printed rounding can vary. Use normal Python with assertions enabled.

- Each row of [energy.json](energy.json) gives two integers m and a. For the explicit Lipschitz example with ε = 2^(−m), the claimed energy lies between a/10¹⁰ and (a+1)/10¹⁰. Here ε controls the smoothing layer, and the actual relative variance of the example is 2ε/15.
- [verify.py](verify.py) encloses the integrals in Sections 7 and 8 with 176-bit complex and real ball arithmetic. The two rational integrands sent to the complex integrator have no cuts. Balls containing a pole do not give a finite enclosure. A data row is accepted only if the real enclosure lies strictly within its claimed interval.
- [compare.py](compare.py) starts with six supporting lines and intersects them at each offset. It integrates in inward distance with 14- and 22-point Gaussian quadrature on geometric panels using 54 decimal places. Along each side the metric trace is quadratic in arclength, so Simpson integration in that direction is exact up to arithmetic precision. The script checks the five brackets independently and also tests rejection of 25 modified inputs.

Only the indicated energies of the Lipschitz trials are certified by the checker. Section 6 explains passage to smooth maps. The lower bound and the asymptotic estimates use the arguments of the note.

## Rebuild the diagram and note

Use Python, Pandoc, TeX Live, rsvg-convert and the DejaVu Sans font with [plot.py](plot.py) and [layout.tex](layout.tex).

```sh
python3 plot.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions including equal supervision and computing resources. Text and data under CC BY 4.0. Code under Apache-2.0.
