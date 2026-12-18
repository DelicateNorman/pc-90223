# PC-90223 · Two planes give a uniform lower bound for clamped XY stiffness

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2331) · [Proof PDF](proof.pdf) · [Full text and references](submission/proof.md) · [Work record](log.md) · [Selected UTC technical actions, drafts and outputs](trace/actions.jsonl)

**Partial result.** For β > 2G(0) the clamped stiffness has liminf at least β − 2G(0) and limsup at most the local-current bound K* from the earlier information estimate. At differentiability points of the zero-field pressure in β the lower bound improves to βm². The proof compares a two-plane Fisher information with two clamped halves of a torus. It uses the moments of a plane tilt, with the tilt strength fixed until after the size limit.

Including the earlier reader estimates, every size accumulation value on either side lies between β − G(0) − o(1) and β − 1/6 + o(1) as β tends to infinity. Hence the limiting low-temperature discrepancy is bounded in limsup by G(0) − 1/6 < 0.0863. We do not prove convergence of the stiffness or equality at fixed temperature.

### Reproduction

Python 3.12.3 with assertions. The first program requires only the standard library.

```sh
python3 -IBS submission/green.py
python3 -m pip install numpy==2.5.5
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB submission/planes.py
```

[Output](check_output.txt). The first program certifies the walk sum and checks the rational constants in the analytic tail bound. The second is a numerical check of the signs and factors on two-spin cuts, comparing rotation scores, split twists, intermediate pinning, and a distributed twist. Its sampled curvature values are not proof inputs. This is an analytic problem without a Commons checker.

Build the PDF with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation, checks, code and drafting. Text and data: CC BY 4.0. Code: Apache-2.0. External materials retain their terms.
