# Signal transduction work

[The 15 routes](signals.tsv) follow [the goal list](../hela-goals.md#signal-transduction) in order. Use the stable task ID and the specific missing step in a branch or issue. A contributor can pick up a reset or a missing participant separately from a route's forward relay.

## Starting point

The table describes the code at `e8d9a287f` before new work. Paths in `owners` are relative to [runs/hela](../../runs/hela). Start with [Coupling.prepare and the shared derivative](../../runs/hela/unified.py). Read each row from input through reset and consumer. Check the current branch for work added since this snapshot.

| Baseline | Routes | Meaning |
| --- | --- | --- |
| connected | S01–S05 | The shared code links the input to a consumer. These five routes are checked on the goals page. |
| conditional | S14 | With regulation and positive ER response settings, a splice probability feeds turnover of the XBP1 active fraction and changes HSPA5 demand. This route has no check on the goals page. |
| partial | S06–S08, S11–S13, S15 | A signaling component or downstream control exists. The specified stimulus still needs a connection. |
| missing | S09, S10 | Both require a new relay and a new regulator input to a target already in the cell. |

A missing participant in the [6,036-gene pulse](../../calibration/hela/unified/pulse/cohorts.csv.gz) means that its abundance is unresolved here. Check optional cohorts before assigning an effective supply, loss or fixed pool. The `cohort_gap` column also flags important simplifications. Check catalyst location, substrate use, finite partner availability and which existing process clears the active form. Record unknown amounts in cell units, concentrations with their compartment, and rates per hour or with explicit conversion.

## Where routes meet

- **S01 and S08** share the FOS:JUN and TCF7L2:CTNNB1 allocation in [EarlyResponse](../../runs/hela/early_response.py). Use the residual free dimers for other sites. A promoter change belongs upstream of the single CCND1 RNA request.
- **S02 and S07** meet at TSC. Combine inhibition before [the RHEB switch](../../runs/hela/mtor.py). Charge nucleotide use there once.
- **S03 and S14** share [eIF2 phosphorylation](../../runs/hela/stress_translation.py). Avoid an extra translation penalty for PERK. ERN1 splicing and ATF6 also share targets.
- **S09 and S10** can use existing JAG1 and MYC transcripts. [TNF-stimulated endothelial cells](https://pubmed.ncbi.nlm.nih.gov/19393188/) support a p50 and p65 input to JAG1 with AP-1 cooperation. [IL-6 and gp130 studies](https://pubmed.ncbi.nlm.nih.gov/9874564/) support STAT3 regulation at the MYC promoter. Treat both as cross-context hypotheses for HeLa. Keep genomic placement and site activity separate.
- **S06, S11–S13 and S15** already have signed inputs and optional partner rules. Pass the active nuclear form into the relevant input. Combining two chains at the same site should produce one contribution. Two gene-level links alone cannot identify a joint site.

List a rule once even if many targets use it. Preserve the distinction between a connection in the code and a response demonstrated in a shared run.
