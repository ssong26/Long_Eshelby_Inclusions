# The strong Eshelby conjecture for eigenstresses with two equal principal values: long inclusions

[![Verify](https://github.com/ssong26/Long_Eshelby_Inclusions/actions/workflows/verify.yml/badge.svg)](https://github.com/ssong26/Long_Eshelby_Inclusions/actions/workflows/verify.yml)

Siyuan Song. Paper: [`paper/long_inclusions.pdf`](paper/long_inclusions.pdf), source [`paper/long_inclusions.tex`](paper/long_inclusions.tex).
Problem: [Physics Commons PC-90197](https://openrsi.foundation/openrsi-physics/commons/p/PC-090197/), proposed by X. Zhang and Z. Cui.

## Result

An inclusion in an infinite isotropic elastic solid carries a uniform eigenstress with principal values k1 = k2 ≠ k3, and the strain inside is uniform. Must the inclusion be an ellipsoid? Let c = k1(1-2ν)/(k3-k1). The question is open for -1 < c < 1/2.

**Theorem 1.1.** Let 0 < c0 < 1 and Λ ≥ 1. There is A0(c0, Λ) such that a bounded connected Lipschitz inclusion with uniform strain and -1 < c ≤ -c0 is an ellipsoid if its matched ellipsoid (determined by the interior field) has semi-axes with a1/a2 ≥ A0 and a2/a3 ≤ Λ, and if |c| ≥ 1/48 or the angle between its long axis and the x3-axis has sine at least 1/4. The inclusion may have any orientation.

**Theorem 1.2.** The first of the two field conditions alone does not give the inequality J ≥ 0 that would settle the case c < 0: there are long connected tilted bodies that satisfy it exactly and have J < 0.

This is a partial result. A0 is not computed. Moderate aspect ratios, flat inclusions, long inclusions with very flat cross-sections, the limit c → 0- and 0 ≤ c < 1/2 are not covered. The bodies of Theorem 1.2 are not claimed to be counterexamples to the conjecture. The conjecture remains open for -1 < c < 1/2.

Zhang's public notes (https://github.com/dawn-yearn/strong-eshelby-conjecture, v0.3.0) announce a stronger statement for c < 0; parts of the argument for long inclusions are not public. The general plan of the proof of Theorem 1.1 is taken from these notes; see Section 1.3 of the paper.

## Contents

| Folder | Content |
|---|---|
| `paper/` | the paper |
| `checks/`, `outputs/` | numerical checks and their output, not part of the proofs |
| `log.md` | work log |

`checks/check_formulas.py` tests condition (M) and two formulas; `checks/check_J.py --full` recomputes the table of J with `checks/tilted_bodies.py`.

## Reproduce

    pip install -r requirements.txt
    sh run_checks.sh

## AI use and review status

The author chose the problem and the direction of the work. The mathematics was found by AI systems: Theorem 1.1 by Claude Opus 5.6 (Claude Code), after reading Zhang's public notes; Theorem 1.2 by GPT-6.3 Astra Light (Codex), checked and shortened by Claude Opus 5.6, which also wrote the programs and the text. Separate sessions of Claude Opus 5.6 reviewed anonymous versions of the paper. The author has not checked the proofs or the text. The full statement is in the paper. The paper has not been peer reviewed. The author takes responsibility for the content.

## Licence

Code (`checks/`, scripts): Apache-2.0, see [`LICENSE`](LICENSE). Paper and outputs: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
