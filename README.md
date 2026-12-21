# Wealth dispersion and aggregate saving in two- and three-period Krusell-Smith economies: certified examples

Tohid Atashbar. Version 1.0, December 2026. Preliminary draft; not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.24792950 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.24792951 .

## What this is

In the model of Krusell and Smith, households with uninsured employment risk save in capital, and next-period aggregate capital depends in principle on the whole wealth distribution; their numerical finding is that the mean alone forecasts it very well. Krusell and Smith (2006) introduced a two-period version of their model as a laboratory for this question. This note is a certified companion to that laboratory, with aggregate and unemployment risk in the last period and with a third period: the two- and three-period economies with a continuum of agents, log utility and a zero borrowing limit, where an equilibrium is a solution of one equation, or of three, and everything can be computed with rigorous error bounds.

The qualitative point is not new. Krusell and Smith (2006) state that the equilibrium of their two-period model is unique, show numerically that aggregate capital depends, slightly, on wealth dispersion beyond the mean, and prove, without a borrowing limit, that its saving rule is convex. What is added here is aggregate and unemployment risk in the last period, a third period, certified numbers and printed proofs. The convexity of saving used in the note is a known result (Carroll and Kimball 1996; with borrowing limits, Huggett 2004 and Carroll, Holm and Kimball 2021); the note prints a short proof because its return on capital depends on the aggregate state.

## Contents

| Path | Content |
|---|---|
| `paper/ks_note.pdf` | The note (15 pages). |
| `paper/ks_note.tex` | LaTeX source. Build with `pdflatex ks_note.tex`, run twice (with MiKTeX add `--disable-installer`). |
| `verification/` | The programs and saved outputs named in the note's section "How to verify", listed below. |
| `LICENSE` | Licences: CC BY 4.0 for the paper and data, MIT for code. |
| `.zenodo.json` | Metadata for an archived release. |

## The statements, in plain words

There is a continuum of agents. Each holds some capital and is employed or unemployed. A firm rents capital and labour; an unemployment benefit is financed by a wage tax. Agents save, cannot borrow, and face employment risk and an aggregate productivity shock in later periods. Three initial distributions are compared. All have aggregate capital 40, the same aggregate shock, the same employment shares, and mean capital 40 within each employment type. In A everyone holds 40; in B, within each type, 30% hold 0 and 70% hold 400/7; in C half hold 20 and half hold 60.

1. **Two periods: uniqueness** (Proposition 1). The two-period economy has exactly one equilibrium. The proof is printed in the note.
2. **Two periods: certified gaps** (Theorem 2, computer-assisted). Next-period capital is larger under B than under A by at least 17750854365/549755813888, which is at least 0.0322886, and larger under C than under A by at least 135906675/137438953472, which is at least 0.00098885. These are at least 0.158% and 0.0048% of next-period capital. So in this economy no function of the aggregate shock and aggregate capital alone, nor of the shock and the mean capital of each employment type, gives equilibrium next-period capital.
3. **Convex saving for any finite horizon** (Theorem 4, Corollary 5): a known result, of which the note prints a short proof. With log utility, a zero borrowing limit, positive labour income and fixed future prices, consumption is concave and saving is convex in cash on hand. Hence a mean-preserving spread of initial cash weakly raises every component of aggregate saving, for every path of future prices. This is a partial-equilibrium statement. Without the borrowing limit the theorem is a case of Theorem 1 of Carroll and Kimball (1996); with a borrowing limit, a riskless return and earnings that are independent over time it is a case of Lemma 1 of Huggett (2004); the comparison of distributions is close to Theorem 1 of Huggett (2004). They are tools here, not additions.
4. **Two periods: the comparison in general equilibrium** (Corollary 6). If the cash distribution of one initial distribution is a mean-preserving spread of that of another, with the same shock and aggregate capital, its equilibrium next-period capital is at least as large.
5. **Three periods: every equilibrium enclosed** (Theorem 8, computer-assisted). For A, B and C, every equilibrium lies in a box about 1e-11 wide, and an equilibrium exists in each box. For every equilibrium under A, every equilibrium under B and every equilibrium under C: capital at the second date is larger under B by at least 0.038319 (0.140%) and under C by at least 0.0012326 (0.0045%); capital at the last date is larger under B by at least 0.037139 after a good shock and 0.049486 after a bad one, and under C by at least 0.0016039 and 0.0024251. Uniqueness is neither proved nor needed.
6. **The benefit rate** (Table 2). The three-period certificate was repeated at benefit rates 0.01 and 0.65 in addition to 0.15. The gaps are positive at all three values, and every gap is smaller at 0.15 than at 0.01 and smaller at 0.65 than at 0.15. Nothing is claimed between these three values.

## Status of each claim

| Claim | Status |
|---|---|
| 1, 3, 4 | Proofs printed in the note. Each was checked step by step a second time, with AI assistance. Not machine-checked. |
| 2 | Interval arithmetic at 60 digits with exact rational end points (`ks2_certify.py`, library mpmath); no floating-point number decides anything. Reproduced by a separately written program in exact rational arithmetic that does not use that library (`ks2_second_reading.py`), which gives the two bounds as the same rationals. |
| 5, 6 | Interval arithmetic with exact rational end points (`ks3_certify.py`, `ks3_nu.py`). Reproduced by a separately written program in exact integer arithmetic (`ks3_second_reading.py`), whose narrower boxes lie inside the certified ones. |
| A check of claim 3 by computation | `convexity_check.py`: the saving rule at the first date of the three-period economy enclosed at 480 cash values; no violation of convexity or of the slope bounds. This is a check of one case, not a proof. |

All programs, and the checks of the proofs, were made with the same AI system and may share blind spots. Nobody other than the author has read the note. **The note has not yet been peer reviewed.**

## The folder `verification/`

Run each command in that folder. The certificates need Python 3.8 or later and mpmath (tested with Python 3.11.0 and mpmath 1.3.0). The three reproduction programs need the standard library only.

| Command (time) | What it prints | Saved output |
|---|---|---|
| `python ks2_certify.py` (about 2 minutes) | Claim 2: the three brackets for next-period capital, the two gap bounds as exact rationals, the constraint status of each group of agents. The model is in `ks2_model.py`. | `ks2_certify_output.txt` |
| `python ks3_certify.py` (about 18 minutes) | Claim 5: for each of A, B, C the box containing every equilibrium, the line stating that the saving map sends the box into itself, the six gap bounds as exact rationals. The model and the certificate routines are in `ks3.py`. | `ks3_certify_output.txt` |
| `python ks3_nu.py 1/100` and `python ks3_nu.py 13/20` (about 23 minutes each) | Claim 6: the rows 0.01 and 0.65 of Table 2. | `ks3_nu_1_output.txt`, `ks3_nu_65_output.txt` |
| `python ks2_second_reading.py` (about 1 minute) | Reproduction for claim 2: the aggregates of A, B, C checked exactly, the three brackets re-certified at their exact end points, the two gap bounds, the constraint status. | `ks2_second_reading_output.txt` |
| `python ks3_second_reading.py 15/100`, and with `1/100` and `13/20` (about 2 minutes each) | Reproduction for claims 5 and 6: the boxes and the six gaps in exact integer arithmetic. | `ks3_second_reading_15_output.txt`, `ks3_second_reading_1_output.txt`, `ks3_second_reading_65_output.txt` |
| `python convexity_check.py` (about 4 minutes) | The search described under "A check of claim 3"; it uses `ks3_second_reading.py`. | `convexity_check_output.txt` |
| `python ks2_nu_sweep.py` (about 9 minutes) | **Not part of the note's claims.** A sweep of the two-period example over eight benefit rates. It was not checked a second time and is not reported in the note. | `ks2_nu_sweep_output.txt` |

Notes for a reader of the programs and outputs:

- The output of `ks3_certify.py` also contains lines marked as floating-point exploration (an approximate equilibrium and a Jacobian). They decide nothing, and no statement of the note uses them.
- The decimal values that the programs print next to the exact rationals are rounded to nearest and are not bounds; the rationals are the reference. In the note every lower bound is rounded down and every interval end outward. The boxes in the outputs are printed to twelve decimals, rounded to nearest; the note moves each end one unit outward.
- The programs are the files as they were run, unchanged. Their comments refer in places to `notes.md` and `ideas.md`: these are the author's working notes, which are not included; the proofs they point to are printed in the note (Proposition 1 and Sections 4 and 5). In `ks2_second_reading.py`, "the audit's certifier" means `ks2_certify.py`. A comment in `ks2_model.py` and `ks2_certify.py` names the source from which the labour-income specification was taken; see Section 2 of the note.
- The three reproduction programs were written separately from the certificates, to check the results a second time: `ks2_second_reading.py` for the two-period example; `ks3_second_reading.py` for the three-period example and the benefit rates; `convexity_check.py` for the search.

## What is not established

- Anything about the infinite horizon: existence or uniqueness of a recursive equilibrium, the size of forecast errors, approximate aggregation. The sizes found here are not comparable with those of the infinite-horizon model.
- Generality in the parameters. The certified numbers are for one set of parameters, chosen by the author, with no persistence of employment after the first date, and for three distributions.
- Uniqueness in three periods. It is not proved and not claimed; the three-period comparison holds for every pair of equilibria.
- A general-equilibrium comparison for three or more periods. Claim 3 is for fixed future prices; the three-period comparison is a computation for A, B and C, not an instance of a theorem.
- Strictness in claim 4: only the weak inequality is stated.
- Monotonicity in the benefit rate: three values were certified, and nothing is claimed between or beyond them.
- Novelty of the ideas: none is claimed. The two-period laboratory, the uniqueness statement, the dependence on dispersion, its direction and the convexity of the two-period saving rule are in Krusell and Smith (2006); convexity of saving for a finite horizon is in Carroll and Kimball (1996), Huggett (2004) and Carroll, Holm and Kimball (2021), apart from the combination of a borrowing limit with a return that depends on the aggregate state, and the partial-equilibrium comparison is close to Theorem 1 of Huggett (2004); existence of equilibrium for finite horizons is stated in Cao (2020). The literature on finite-horizon versions of the model is not surveyed.
- Not checked: the interval routines of mpmath (the reproductions do not use that library and agree with the certificates); the reproduction programs themselves have not been checked a second time; the exact law of large numbers for a continuum of agents is assumed; the proofs of several cited results were not checked, as the note's section "Limits" says.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of the AI system Claude (Anthropic) and his own tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the AI system was used to derive and check proofs, to write the programs, to run the computations and to draft the text. The statements obtained by computation were reproduced by separately written programs, and every proof was checked step by step a second time with AI assistance; these checks relied on the same AI system and may therefore share blind spots. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Licence

The note, the saved outputs and the other data and text are licensed under Creative Commons Attribution 4.0 International (CC BY 4.0). The programs in `verification/` are licensed under the MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Wealth dispersion and aggregate saving in two- and three-period Krusell-Smith economies: certified examples.* Version 1.0, December 2026. https://doi.org/10.5281/zenodo.24792950 (all versions); https://github.com/tatashbar/krusell-smith-finite-horizon-certified-examples.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
