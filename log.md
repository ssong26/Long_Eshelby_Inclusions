# Work log

All entries are of 31 December 2026 unless stated otherwise.

- **Condition (F) alone.** Several attempts to prove J ≥ 0 from (F) alone failed; numerical bodies of moderate length all had J > 0. GPT-6.3 Astra Light (Codex) then found long bodies with J < 0 (Theorem 1.2). Claude Opus 5.6 checked the proof step by step and confirmed the sign with an independent boundary-integral computation. An explicit but enormous length given by Codex was not checked and is not used in the paper.
- **Both conditions, long inclusions.** Claude Opus 5.6 read the public notes of D. Zhang (v0.3.0), took from them the plan of a contradiction limit with separate treatment of the middle and the ends, and worked out a proof of Theorem 1.1. Seven working versions. Reviews in separate sessions found gaps, mainly in the passage from the logarithmic order to the scale of the width and in the planar problem; the planar step was rewritten with Schwarz functions. The conditions of the cited theorems of Sakai were compared with the original paper.
- **Second look at the planar step.** Gemini Neon, given only the planar problem, found another proof of its conclusion.
- **Paper.** Written by Claude Opus 5.6. Every lemma was derived again; a citation for the commutator bound was replaced by a direct proof (Lemma 2.3).
- **Anonymous review 1** (five sessions, one part each). No theorem was refuted. Repaired: the case that the inclusion and the matched ellipsoid have disjoint projections (Lemma 6.9), distances in the induction (Proposition 7.1), a cut-off function with a jump (Lemma 6.1), several missing reasons, and two checking programs that accepted NaN.
- **Anonymous review 2** (two sessions). No theorem was refuted; short missing explanations were added. These last additions were not reviewed again.
- **Literature.** No earlier result of the type of Theorem 1.2 was found. Theorem 1.1 was compared with the public notes of Zhang and with arXiv:2612.48237.
