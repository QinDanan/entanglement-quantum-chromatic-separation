# Strict Separation of Entanglement-Assisted and Quantum Chromatic Numbers

An explicit family of finite graphs separates general entanglement-assisted zero-error source coding from quantum graph coloring, including commuting-operator strategies.

**Manuscript** [Read the paper (PDF)](paper/paper.pdf)  
**Status** Public preprint · **Version** 1.0.1 · 2026-12-23

## Problem and prior work

[Briët, Buhrman, Laurent, Piovesan, and Scarpa](https://arxiv.org/abs/1308.4283) (2015, Section 8) asked whether the entanglement-assisted chromatic number can be strictly smaller than the quantum chromatic number.

## Main result

For every integer k ≥ 4, the manuscript constructs a graph Gₖ on 511 + k vertices satisfying ω(Gₖ) = χ*(Gₖ) = k < k + 1 = χqc(Gₖ) = χqa(Gₖ) = χq(Gₖ) = χ(Gₖ).

- G₄ has 515 vertices and 2,141 edges. Four classical symbols suffice with a four-dimensional rational entanglement-assisted protocol; quantum coloring requires five colors.
- The optimal finite-dimensional pure-state protocols force a non-projective measurement effect with eigenvalue 2/3 at one vertex.
- The construction gives undecidability and an uncomputable dimension-growth consequence for the certified instances described in the paper.

**Scope** The separation concerns one-shot zero-error source coding versus quantum graph coloring. It is not a claim that maximal entanglement is insufficient or a separation of asymptotic Shannon capacities. The general dimension-independent lower bound is established analytically in the manuscript, not inferred from finite tests.

## Reproduce

Python 3.10+ is required. The certificate auditor uses only the standard library; the constructor uses SymPy.

```bash
python3 -m pip install -r code/requirements.txt
python3 code/audit.py
python3 code/verify.py --k 4 --switch-test
python3 code/verify.py --k 5
python3 code/verify.py --k 8
```

The auditor checks the [rational certificate](artifacts/G4.json), including 8,564 edge-color zero products and all 321 four-cliques. See the [verification log](artifacts/verification_log.txt). The auditor's certificate path is adapted to this repository layout; the mathematical checks are unchanged.

## Records and versions

- [Zenodo preprint, DOI: 10.5281/zenodo.25550050](https://doi.org/10.5281/zenodo.25550050) · Preferred paper record. The repository PDF matches the deposited file.

## Citation

See [CITATION.cff](CITATION.cff) for citation metadata.

## License

See [LICENSES.md](LICENSES.md) for the manuscript, verification code, and certificate licenses.
