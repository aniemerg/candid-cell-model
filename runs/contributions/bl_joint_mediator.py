"""Human MED4, MED9, MED11, MED29, MED30, MED31 in a shared nucleus cohort.

Reviewed UniProtKB 2026_04, MED4 (Q9NPJ6), MED9 (Q9NWA0), MED11 (Q9P086), MED29
(Q9NX70), MED30 (Q96HR3), MED31 (Q9Y3C7).
These are subunits of human Mediator. Consider a single matched set spanning multiple
modules for Pol II transcription, without requiring the kinase module. Membership does
not imply that these six form an isolated particle. PMID 15175163, 15989967, DOI
10.1038/s41586-021-03555-7.
N-terminal evidence, MED4 PMID 22814378, MED9 PMID 22814378, MED11 PMID 22814378,
MED29 PMID 19413330, MED30 PMID 19369195, MED31 PMID 22814378. Detection assigns no
kinetic selectivity.

These six contributions to a single Mediator precursor must still acquire the
MED7-MED21 hinge and MED6 before entering the pool used by Pol II. No extra
transcription event is assigned.
The assumed finite complementary unit contains the remaining core and associated
structural subunits except MED6, MED7 and MED21, with the kinase module excluded.
Assume the commitment order MED11 then MED4 then MED9 then MED31 then MED30 then
MED29. This is an accounting choice, without a structural claim about consecutive
contacts. Each committed unit retains all previously incorporated members for this
pulse.

Use both terminal forms equally. Preserve original supply, free turnover and the prior
amount of every shared pool. Occupancy and any nuclear residence protect against free
cytosolic loss. Rate and amount choices below are synthetic. See runs.joint_clients
for units and the individual balances.
"""
from cellmodel import T, U
from runs.joint_clients import connect
from runs.contributions.l09_med21 import remainder as target
from runs.contributions.bl_nta_med4 import client as med4
from runs.contributions.bl_nta_med9 import client as med9
from runs.contributions.bl_nta_med11 import client as med11
from runs.contributions.bl_nta_med29 import client as med29
from runs.contributions.bl_nta_med30 import client as med30
from runs.contributions.bl_nta_med31 import client as med31


parts, start = connect(
    "mediator", (
        ("MED11", med11),
        ("MED4", med4),
        ("MED9", med9),
        ("MED31", med31),
        ("MED30", med30),
        ("MED29", med29),
    ), target,
    association=1 / (U * T), release=1 / T,
    exchange=(0.5 / T, 0.5 / T),
    support=0.25 * U, commit=1 / T,
)
