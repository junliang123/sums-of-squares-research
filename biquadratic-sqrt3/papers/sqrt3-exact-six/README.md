# Six squares over ℤ[√3] and the Pythagoras numbers of biquadratic integer rings

Junliang Li and Chengwei Cui. Research preprint, 3 December 2026. The main theorem gives the binary quadratic Waring number 6 over ℤ[√3] and the exact Pythagoras number 6 for all squarefree integers $s>14$ coprime to 3.

[Read the PDF](https://github.com/junliang123/sums-of-squares-research/blob/sqrt3-exact-six-v1/biquadratic-sqrt3/papers/sqrt3-exact-six/sqrt3-exact-six.pdf) · [Proof notes and computation](https://github.com/junliang123/sums-of-squares-research/tree/sqrt3-exact-six-v1/biquadratic-sqrt3)

## Build

Run `tectonic main.tex` in this directory. The resulting `main.pdf` is distributed as `sqrt3-exact-six.pdf`. A standard TeX Live installation can instead run `latexmk -xelatex main.tex`. The bibliography is part of the LaTeX source. The reference PDF was built with Tectonic 0.17.0.

## Verify the mathematical certificates

Run the following commands in the directory containing `verification/` (the `biquadratic-sqrt3` directory of the public repository). Use Python 3 with assertions enabled and a C++17 compiler invoked as `g++`. The release check also reads the results of earlier computations provided in the archive.

```sh
python -B verification/binary-six-window/release.py
python -B verification/binary-third-local/refine.py
python -B verification/binary-third-cover/replay.py --jobs 4
python -B verification/binary-third-cover/lower.py
python -B verification/binary-third-cover/release.py
```

The replay verifies each stored integral Gram matrix and determines the number of eligible forms separately for each leading coefficient. The 1,230,509 disjoint records cover 1,590,217 forms. To search for the witnesses again, run `python -B verification/binary-third-cover/cover.py --jobs 4`. The two fixed inputs have the following SHA-256 digests.

| File under `verification/` | SHA-256 |
|---|---|
| `binary-third-local/head-cutoffs-refined.txt` | `49494e5eea6cd9009b893eabda157846e843efe13681ec7c114b2e4f97636626` |
| `binary-third-cover/witnesses.bin.gz` | `3b2df04a90e20b01336fd3458fcc8028cfcfdb58b5ac5bebb0adc7315e6f798a` |
