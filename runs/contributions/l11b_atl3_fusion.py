"""A second atlastin cohort, ATL3, competing for the same contacts and GTP.

GP-Q6DD88-0016320 is the human GO annotation ATL3 Q6DD88, GO:0016320
endoplasmic reticulum membrane fusion. The cell models this process for
one paralog only: l08_atl1 counts ATL1 pair equivalents, spends two GTP
per fusion attempt from the pool it notes is shared with eIF2 reloading,
and turns apposed ER contacts into fused ones, with l11b_atl1_hvr adding
the tethering step and the HVR phosphorylation split. ATL3 is a distinct
gene with the same annotated activity at the same membrane, and nothing
in the cell represented it.

What moves, between which compartments, and what uses it. The pools that
move are the apposed ER contacts, which become fused contacts, and the
guanine nucleotides: each attempt, productive or not, moves two GTP to
GDP and releases two phosphate to the cytosol. Source and destination
are both the ER membrane, since this is homotypic fusion rather than
transport, and the contacts come from the ATL1-dependent tethering step
in l11b_atl1_hvr. What uses the result at the destination is the rest of
the GTP economy: the same GTP pool feeds eIF2 reloading, so a second
atlastin cohort raises the nucleotide cost of maintaining the ER network
and lowers what the translation route sees, and both cohorts draw on the
one contact pool through the policy l08_atl1 now publishes.

Reuse, not a second mechanism. This file instantiates l08_atl1's own
AtlastinFusion on its own ATL3 stock with the same contacts, fused, GTP,
GDP and phosphate stocks, rather than writing a second fusion
mechanism, exactly as l12_ampk_assembly reuses one trimer component for
the gamma1 and gamma3 cohorts. Nothing is duplicated: ATL1 keeps its own
cohort, supply, loss and HVR states, and ATL3 gets its own cohort here.

Values. Measured: the activity and the compartment (GO:0016320, ER
membrane). Deliberately not assumed: any isoform difference. In vitro
work reports that the atlastin paralogs differ in GTPase and fusion
efficiency, but this file does not encode a ratio, so it borrows ATL1's
coefficients unchanged and leaves the cohort size as the only difference
between the two. Assumed: a 0.25 U ATL3 cohort, half the ATL1 reference
cohort, as an illustrative second cohort rather than an abundance, since
no copy number is supplied with this claim, with a balanced supply and
the 0.1/T loss l08_atl1 assumes for pair equivalents. A reader comparing
the two cohorts should treat the split as illustrative.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_atl1 import AtlastinFusion, contacts, fused
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


pairs = cell.stock(cytosol, "er_active_atl3_pair_equivalents", U)
parts: tuple[Component, ...] = (
    AtlastinFusion(pairs=pairs, open_contacts=contacts, fused=fused, donor=gtp, spent=gdp,
                   phosphate=phosphate_c).named("l11b_atl3_fusion"),
    synthesis(pairs, 0.025 * U / T, source="Balanced supply holding the declared 0.25 U ATL3 "
              "cohort at the loss below. Assumed; no ATL3 abundance is supplied with this "
              "claim, and the cohort is an illustrative second atlastin pool."),
    degradation(pairs, 0.1 / T, source="Borrow l08_atl1's assumed 10 T pair-equivalent "
                "lifetime so the two atlastin cohorts share one scale."),
)
start: dict[Stock, Quantity] = {pairs: 0.25 * U}
