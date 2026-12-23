# Notes of a calculation and derived stresses, December 2026

**Status:** §1 [P33] is Proposed and not part of OSMF until it is agreed. §2 [P34] is Agreed; the text that holds is in
[`../results.md`](../results.md) §2.1. The decision IDs below are in [`../decisions.md`](../decisions.md). The solver `osmf-solve` already works this way.

## 1. The notes of a calculation in the results file [P33]

A solver has things to say about a Case that a reader of the results needs: a part of a load that reached no element, a
value that was assumed, input that was read in a simpler way. The `.smr` has no place for them, so they are lost once the
screen is closed.

**Proposal.** A Case group has an optional attribute `notes`: a string with one note per line. It is text for people; a
program shows it and does not interpret it. `completion` still says whether the Case is usable [P26].

`osmf-solve` writes this attribute now, and the validator reports it as unknown with a `warning` [P23].

## 2. Derived stresses of a Combination [P34]

`shell_stress` and `solid_stress` hold components that add up (`sx`, `sy`, …) and values that follow from them: `s1`, `s2`,
`s3`, `von_mises` and `tmax`. The superposition of [P15] holds for the first kind only. *Example:* a bar with +P in one Case
and −P in another has no stress in their sum, while adding the von Mises stresses gives twice the stress of one Case.

**Proposal.** In a Combination, an Envelope and a staged calculation:

- The derived values are calculated from the summed components of one situation, and are never added.
- With ranges or choices, their extremes are those over the situations of the Combination.
- Where the components of a term do not occur at the same time (traffic, response spectrum), the derived values have no value (NaN) [P11].

*Open point:* how exact the extremes must be when a Combination has very many situations. `osmf-solve` searches from
the situations that govern one of the components, which can miss a slightly larger value.
