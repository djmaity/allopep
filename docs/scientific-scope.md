# Scientific interpretation

AlloPep provides candidate sites, generated complexes, physical-validation
records, and empirical rankings. Keep the evidence for those stages distinct
when choosing candidates or reporting results.

## What each result supports

| Result | Supported interpretation | Further evidence needed |
| --- | --- | --- |
| High GAPS residue or pocket score | The model prioritizes this receptor region under the current selector. | Experimental allosteric relevance and independence from model training data. |
| Successful generation or OpenMM relaxation | A candidate was produced and processed. | Passing physical validation and any claim of stability. |
| AlloPep `valid` status | The candidate passed the implemented physical checks. | Native pose accuracy, binding, function, comprehensive stereochemical assessment, and dynamics. |
| Favorable rigid-pose Vina total | The fixed-pose scorer ranks the candidate favorably among the scored cohort. | Calibrated affinity prediction and held-out performance on generated peptides. |
| Native-pocket recovery | A selected receptor set overlaps a specified native contact set under an explicit metric. | Allosteric activity, peptide design success, and generalization beyond the evaluation cohort. |
| Completed MD run | A trajectory of that complex was produced under the recorded protocol. | Convergence, and the run diagnostics below before any matrix from it is used. |
| Cross-correlation matrix (DCCM) | C-alpha displacements were correlated as stated over the analysed frames of **one** trajectory. | Replicate agreement, an apo reference, and calibration against function. |
| Difference from the cohort mean | One candidate's receptor correlations differ from the average of the simulated candidates. | Any claim about the unbound receptor, since no apo state was simulated. |

## Dynamics evidence

The [dynamics stage](dynamics.md) simulates each candidate **once**. A single
unreplicated trajectory is a sample, not an estimate: correlation matrices
from independent seeds of the same system differ, and nothing in this
pipeline measures how much. Report the protocol, the production length, the
analysed frame count, and the seed with any matrix, and do not describe a
difference between two candidates as significant without replicates.

No apo receptor is simulated. The receptor-only matrix is the receptor block
of the holo trajectory, so:

1. It is **not** an apo reference. Differencing two candidates, or one
   candidate against the cohort mean, compares bound states with each other.
2. A change in receptor correlation cannot be attributed to peptide binding
   on this evidence. That attribution needs the free receptor simulated under
   the same protocol.
3. The cohort mean depends on which candidates were simulated, so it shifts
   when the cohort changes. State the cohort whenever a difference map is
   reported.

Check the run diagnostics before reading any matrix. A peptide that leaves
its site, a receptor that unfolds, or a thermostat that did not hold all
produce complete trajectories and plausible heatmaps.
`structure_md_summary.csv` reports contact counts, RMSD, mean temperature,
and a `peptide_dissociated` flag for exactly this reason. A matrix from a
dissociated run does not describe a complex.

Equilibration frames are never written, but the production length itself is
not evidence of equilibration. Correlated motion measured over 100 ns
reflects the conformations visited in 100 ns from one relaxed starting
structure, not the system's equilibrium distribution.

The stage deliberately produces no ranking. Nothing here is calibrated to
say that a larger correlation change means a better peptide, so the Vina
ranking remains the pipeline's only ordering and no DCCM quantity enters it.

## Physical validity and repair

The gate checks specific peptide geometry, conformation, completeness, and
contact requirements. It is stricter than a basic evaluator flag that checks
only peptide length and Cα completeness. Name the validator and policy when
reporting a valid fraction.

Local minimization is a preparation step, not evidence of dynamic stability.
Favorable contacts or scores cannot compensate for failed chirality, peptide
bond, completeness, or clash criteria. Modified structures require full
revalidation. Do not describe relaxed thresholds as repaired coordinates.

## Pocket-recovery evidence

An earlier selector optimization was recorded in a saved report that is not
part of this repository. Its radius-limited pockets, score cutoff,
relative-accessibility settings, and neighborhood blending differ from the
current connected-pocket selector.

That historical search tested the first pocket only. Its full-cohort best
setting was an **in-sample selection result**; the grouped selection analysis
was **internal evaluation**, not an external validation of one fixed setting.
Neither establishes the current selector's recovery or the recovery of later
ranked pockets. Earlier connected-pocket experiments also used different
thresholds.

The benchmark code and saved artifacts are not tracked in this repository and
are not available from this checkout. Any reuse of those results must restate
the exact selector, cohort, native-label definition, rank convention, and
metric threshold. A 5 Å heavy-atom native contact definition and an 8 Å Cα
definition are different labels; strict `>` and inclusive `>=` cutoffs also
produce different success counts.

## Fair comparisons and reproducible reports

When comparing models or settings:

1. Pair receptor/target IDs and sample indices, using the same number of
   structures per target for each method.
2. State whether results concern all attempts, available complexes, valid
   complexes, selected structures, or successfully scored structures.
3. Report invalidity separately from generation, relaxation, validation, and
   scoring errors. Rejection categories can overlap.
4. Separate full-cohort fitting or tuning from grouped held-out evaluation.
   Record sequence-similarity grouping and leakage checks when relevant.
5. Preserve the input, code/checkpoint/weight hashes, selected pocket identities,
   raw reports, and selection rules. Keep the original cohort reports when
   rechecking or reranking available structures.

The artifacts described in [Outputs and visualization](outputs.md) support
these audits. Experimental affinity, allosteric activity, and dynamic stability
of the generated peptides have not been established by this pipeline alone.
