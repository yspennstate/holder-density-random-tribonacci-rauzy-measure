# A Hölder continuous density for the random tribonacci Rauzy measure

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25115444.svg)](https://doi.org/10.5281/zenodo.25115444)

Current version on Zenodo: https://doi.org/10.5281/zenodo.25164659

Yitzchak Shmalo, December 2026.

## Abstract

Gohlke, Mitchell, Rust and Samuel showed that the Rauzy measure of a compatible irreducible Pisot random substitution is
absolutely continuous with a bounded density, and asked how smooth this density is. For the random tribonacci
substitution $1\mapsto12$ with probability $p$ and $1\mapsto21$ with probability $1-p$, $2\mapsto13$, $3\mapsto1$, we show
that for every $0<p<1$ the density is globally Hölder continuous on the contracting plane. The proof lifts the density to fibres over a torus, where the
random substitution acts by a column-stochastic map, and couples any two points of a fibre within eight steps with
probability at least $\min(p,1-p)^{16}$. The coupling rests on a finite interval computation in exact arithmetic, which is
distributed with the paper.

## Files

- `holder-density-random-tribonacci-rauzy-measure.tex`, `holder-density-random-tribonacci-rauzy-measure.pdf`: the paper.
- `certify.py`, output `CERTIFY.log`: the merging certificate of Lemma 3.1 in exact arithmetic, together with an
  independent test that enumerates the prefix vectors that can occur.
- `check_merger.py`, output `CHECK.log`: a second, independently written exact check of the same table.

Both scripts use Python 3 and its standard library only: `python3 certify.py > CERTIFY.log`, and similarly for the other.
