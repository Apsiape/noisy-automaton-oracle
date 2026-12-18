# A noisy cellular automaton that selects its own oracle

Seth Douglas and Nidhal Mghirbi. Version 1.1.0 (2026-12-13). [All versions on Zenodo (DOI 10.5281/zenodo.25136265)](https://doi.org/10.5281/zenodo.25136265).

**This is a preprint. It has not been peer reviewed.**

## Abstract

Can a noisy lattice started from fair coins settle into a state whose density encodes the halting problem? Earlier work gave an observer access to such a number under a supplied stationary law, while a computably started copy of the same rule offered no effective way to tell when to read it. We construct a probabilistic cellular automaton that selects such a law from one independent fair bit per site. Every local transition has strictly positive rational probability. The whole distribution converges on finite windows, and the limiting mean of a single bit has exactly the Turing degree of the halting problem. The dynamics builds a common input for a protected computation. We show that the time since its last logical restart tends to infinity in probability. The initial state needs neither a marked tape nor a seed copied across space. This way of growing a hidden number from fair coins is fragile. Arbitrarily small rational changes to the seed layers make the entire limiting law computable. For order-preserving sources we bound how often a shared sign can survive a change of bias. This existence proof uses fifteen dimensions, a very large alphabet, a wide neighborhood and very long time scales. No computable waiting time certifies the requested accuracy from the start. In the stationary limit, independent bits along one coordinate line let an observer estimate the density to any prescribed precision and confidence from one configuration.

## Contents

- `CHANGES-1.1.0.md`: the changes in this version.
- `noisy-automaton-oracle.pdf`: the paper.
- `paper/`: the LaTeX source and, in `paper/anc/`, the programs it describes.
- `README.txt`: the archive's own description, with build and run instructions.

## Licensing

Text and figures: CC BY 4.0. Programs in paper/anc/: MIT License. Licence texts: `LICENSE-CC-BY-4.0.txt`, `LICENSE-MIT.txt`.

## Citation

Please cite the paper through its Zenodo record, [doi:10.5281/zenodo.25136265](https://doi.org/10.5281/zenodo.25136265). `CITATION.cff` gives the same in machine-readable form.
