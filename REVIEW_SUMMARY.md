# Review summary (internal, AI-assisted)

This release has had internal AI-assisted review only. It is not peer review, independent external reproduction
or formal verification.

## What was done (2 December 2026)

1. The candidate was prepared by a lead running Codex (model gpt-6-astra). The 16 originally cited works were
   obtained and read in full by members of the internal team, the two references added during the audit were
   checked at the cited results, and the Evidence Press corpus was searched for overlap. A later preprint
   (Geng, arXiv:2610.10667) was also read in full to screen for overlap.
2. A five-role review (editor, methodology, domain, perspective, devil's advocate) by Codex workers. The five
   perspectives are simulated roles of one model, not five independent reviewers.
3. One revision round: scope and attribution rewritten, explicit checks that remain active under `python -O`,
   a separately implemented exact four-boundary enumeration, and one bounded extension (Proposition 3,
   finitely many heavy observer weights). Two further same-model proof checks examined the extension.
4. A cross-model audit by Claude (Anthropic), recorded as AI-assisted adversarial review. It independently
   re-derived the four-boundary coefficient by labelled-partition enumeration and by differentiating the
   moment generating function, checked Theorem 1 by density integration and its own Monte Carlo, followed the
   product converse and trace anchor of Theorem 2 line by line, and checked the Hermitian extension and the
   square-root step of Proposition 3. It found no blocking issue; its requested actions are listed below.
5. The lead applied every audit action, reran all eight programs under normal and optimized Python
   (2,728 explicit checks per suite), confirmed that deliberately wrong values are rejected, and rebuilt and
   inspected all 15 pages of the PDF.

No reviewer or model found an error in a theorem. The theorem statements were unchanged by the audit.

## Main objections and how they were resolved

| Objection | Resolution |
|---|---|
| The abstract conflated uniform preservation, rank and intrinsic physical dimension | Retitled; the abstract names real orthogonal preparations, positive norms, a prescribed matter space, `k → ∞`, convergence in probability and the unchanged encoding |
| The contribution was obscured by known special functions | The introduction credits Peng–Tian–Yu for the Gaussian-product (doubleton) ensemble, the classical correlation law (Letac–Piccioni; Ly et al.) and HUZ Appendix B for the two-factor code; the uniform converse and its finite-error consequence are foregrounded. No new general distribution is claimed |
| The projector on encoded rays need not be operationally accessible | Stated where the probability is defined and in the closing limits; the fixed encoding is distinguished from improved reconstructions (Akers et al.; Higginbotham) |
| The four-boundary coefficient differs from the coefficient printed in HUZ | Separate exact enumeration of labelled partitions plus a symbolic genus sum give `x(1−x)` under the stated surface rules, against the printed `x(1+x)`. The audit confirmed the label and pairing multiplicities agree with HUZ, so the discrepancy is confined to the genus factor; the paper now says so explicitly. It is presented as a discrepancy under the stated surface rules only |
| HUZ Appendix B already contains the two-factor mechanism | Section 7 cancels the common Haar-row norms and credits the structured code; this paper evaluates the normalised ratio |
| Physical meaning of complex observer densities | The Hermitian treatment is called a mathematical extension requiring a compatible real structure |
| Random or adaptive observer weights could break Theorem 2 | Weights and the matter space are prescribed independently of the amplitudes; Proposition 3 states row independence within and between factors |
| Bare `assert` statements vanish under `python -O` | Every check raises explicitly; altered programs fail under `-O` with no success receipt |
| A density check sorted dimensions before testing symmetry | The supplied order is integrated and the exchanged mean evaluated separately |
| Floating values were labelled exact | Numerical fields renamed; Monte Carlo standard errors and quadrature checks stated; no interval certification is claimed |
| Monte Carlo acceptance band too loose; two shipped residuals near three standard errors (audit S1) | 1,000,000 draws per Hermitian case with the unchanged seed 2714412 and a gate of four standard errors plus 2e−8; the original 120,000-draw values are retained under `baseline`; no paper number changed |
| The amplitudes were described as a Poisson mixture of Wishart matrices (audit S2) | Replaced throughout by the Peng–Tian–Yu Gaussian-product (doubleton) ensemble |
| The abstract used undefined specialist terms and attributed the surface rules ambiguously (audit M1) | Abstract rewritten in plain language after its context sentence; the surface rules are identified as HUZ's |
| Page locator for HUZ's normalised ratio (audit M3) | Confirmed on printed p. 18 of the journal PDF |
| Two classical Beta laws were used without a citation (audit M4) | Kang–Oh Proposition 3.1 and Chiani Eq. (1) cited; a pointer to Benaych-Georges–Nadakuditi added for finite-rank perturbations |
| The Poisson-mixing subsequence argument was terse (audit M5) | Uniform convergence over typical sectors and the contradiction via Theorem 2 spelled out |

## Limits that remain

The setting is a free-worldline topological model with independent real Gaussian amplitudes, deterministic
observer weights and a matter space chosen independently of the amplitudes. The uniform theorem concerns the
unchanged encoding, not observer operations optimized for discrimination, and its worst pair may depend on the
realised matrix. The Hermitian-density treatment is a mathematical extension. The thermal example assumes a
joint Gaussian probe law that an ETH second moment alone does not supply. No universal limit on observers in
interacting quantum gravity follows. Numerical quadrature and Monte Carlo values are not interval-certified. The
literature search was of limited scope and is not a novelty certificate.
