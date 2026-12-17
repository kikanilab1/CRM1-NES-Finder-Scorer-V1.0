# Classification policy

Classification schema 2.7.6-rc1.4-p0.1 applies the RC1.4 manuscript rules with one distance-dependent P0 rule (below). Detection and scoring are independent of classification. I/L/V/F/M are strict scoring hydrophobes; A/T supplement classification as described below. Physical pocket occupancy is distinct from class-defining occupancy. P0–P4 are physical CRM1 pockets. Spacings count intervening residues.

| Class | Forward register | Intervening gaps |
|---|---|---|
| 1a | P0–P4 | 2–3–2–1 |
| 1b | P0–P4 | 2–2–2–1 |
| 1c | P0–P4 | 2–3–3–1 |
| 1d | P0–P4 | 2–2–3–1 |
| 2 | P0–P4 | 2–1–2–1 |
| 3 | P0–P3 | 2–3–2 |
| 4 | P0–P4 | 2–3–2–3 |
| 5a | P0 P1 P2 P4 | 2–3–4 |
| 5b | P0 P1 P2 P4 | 3–2–4 |
| 5c | P0 P2 P3 P4 | 6–3–2 |
| 5d | P0 P2 P3 P4 | 5–2–1 |
| 5e | P0 P2 P3 P4 | 6–2–3 |
| 5f | P0 P2 P3 P4 | 4–2–1 |
| 5g | P0 P1 P3 P4 | 3–6–3 |

Reverse classes use reversed N-to-C spacings with fixed physical pockets. For classes 1, 2 and 4, the exact P1–P4 core can define the class when P0 is absent or supplemental, subject to the P0 rule below. Class 3 requires P0–P3. Class 5 uses exact skip-register rules. In classes 1–4 the core permits at most one A/T; tail A/T is extended, with reverse compensation requiring L/I/F/M at in-register P0. Canonical reverse P3/P4 requires at least one L/F/M. P/W in restricted spacers and the class 4 Pro requirement have extended-class exceptions. Class 5 uses A/T and skip-spacer P/W extension rules. `_Ex` denotes extended chemistry/spacer allowances. `-R` denotes reverse orientation. Undefined is a valid output and does not imply nonfunctionality.

## Distance-dependent P0 rule

For a Class 1, 2 or 4 assignment under the RC1.4 register rules (including reverse and extended forms) with all five assigned classification pockets, a scorer-assigned I/L/V/F/M at P0 is mandatory when its unrounded side-chain-centroid distance is strictly below 1.5 Å. If P1–P0 has a gap other than two intervening residues, the label becomes `undefined` or `undefined-R`. A canonical off-register P0 at ≥1.5 Å may remain supplemental to a valid P1–P4 core. A valid in-register P0 is never removed by this cutoff. Missing or nonfinite distances do not trigger the rule. Other anchor chemistries, classes, pocket assignments, orientation, scoring and consensus voting are not affected. Because the rule is applied to each model, it can change the modal consensus class. The cutoff is an operational geometric convention, not an experimentally established binding-energy or functional cutoff.

The classification register columns retain the assigned anchor map and spacings, including supplemental P0, for auditability. The pocket schematic and groove map identify a weak off-register supplemental P0 in light blue; the schematic also shows the class-defining core. No other pocket receives the supplemental P0 color. The engine and `p0_policy.py` define the exact acceptance logic.
