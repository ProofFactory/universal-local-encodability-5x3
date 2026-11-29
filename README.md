# Universal local encodability in dimension 5 × 3

**ProofFactory**

An icosahedral construction of a Hilbert–Schmidt orthonormal basis of fifteen complex 5 × 3 matrices with any prescribed normalized singular-value spectrum. The result addresses the exceptional case in Eisfeld, Kampermann and Wyderka, [Theorem IV.3](https://arxiv.org/abs/2611.16921v1).

## Files

- [Paper (PDF)](outputs/ule_5x3.pdf)
- [Standalone LaTeX source](outputs/ule_5x3.tex)
- [Exact verification program](outputs/verify_5x3.py)
- [First independent AI audit](research/audit/ule_5x3_signed_audit.md)
- [Second independent AI audit](research/audit/independent_verdict.pdf)

OpenAI Codex (Ultra reasoning) developed the construction and manuscript; two separate Codex sessions independently audited the mathematical argument. ProofFactory is the project name.

## Reproduce

From the extracted directory (Python 3, standard library):

```sh
sha256sum --check SHA256SUMS
python3 -I -B outputs/verify_5x3.py
python3 -I -B research/audit/run_audit_checks.py
python3 -I -B research/verify_appendix.py
```

The audits identify the exact earlier source in `research/audit/reviewed/`. Their original records are unchanged. The released manuscript incorporates clarifications and project attribution. To compile the standalone source, run pdfLaTeX twice.

```sh
mkdir -p build
pdflatex -no-shell-escape -halt-on-error -interaction=batchmode -output-directory=build outputs/ule_5x3.tex
pdflatex -no-shell-escape -halt-on-error -interaction=batchmode -output-directory=build outputs/ule_5x3.tex
```
