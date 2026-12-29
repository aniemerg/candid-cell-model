"""Q8N3F8 MICAL-L1 and Q9NZN3 EHD3. Vary endosomal EHD3 at fixed
MICAL-L1, Rab8A and EHD1 and compare the MICAL-L1:Rab8A tubules that
carry EHD1, the transferrin receptor returned through them, and the
MICAL-L1 left for the centriolar route (l01_micall1_rab8, l01_micall1).

PMID 19864458 (Sharma 2009, Mol Biol Cell; HeLa cells and binding
assays) reports MICAL-L1 interaction with both EHD1 and EHD3 and
links MICAL-L1 to tubular recycling endosomes and receptor recycling.
l01_micall1_rab8 took the EHD1 branch from this paper, the one the
recycling data cover. The EHD3 branch it also reports was left out and
is added here.

Demonstrated: the MICAL-L1 to EHD3 interaction. Assumed: 1:1 binding
on the same Rab8A-bearing scaffold and the rates, which are the EHD1
values of that file unchanged, so the two EHD proteins compete on
equal terms and the split follows their amounts.

Limited case. An EHD3 on the tubule is written as occupancy only: it
takes the scaffold out of the pool that EHD1 can load, so more EHD3
means less EHD1-driven transferrin return at fixed EHD1. No
EHD3-driven cargo return is written, because this paper shows the
interaction and not a recycling step for EHD3, and its ATPase and
tubulating activity are known but not measured here against EHD1.
That is an unknown and not a zero: a later file can give this state
its own return cycle and the occupancy term will still hold.
The hepatocyte total of 5.27e4 copies per cell in the entry is not an
endosomal free amount and is not converted to U. Empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_micall1_rab8 import TubuleScaffold, pair
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThirdEhdRetention(TubuleScaffold):
    source = (
        "PMID 19864458 gives the interaction, no affinity. The EHD1 "
        "values of l01_micall1_rab8 unchanged: 1/(U T) encounter and "
        "2 T residence on the Rab8A-bearing scaffold."
    )


# Owned here: endosomal EHD3 and the tubule it occupies. The
# MICAL-L1:Rab8A-GTP scaffold keeps its owner, l01_micall1_rab8, and
# its policy there (micall1_rab8a_access), under which this retention
# competes with EHD1 loading. EHD3 carries its own policy because its
# capture competes with its loss. The occupied state has one route out.
ehd3 = cell.stock(cytosol, "endosomal_ehd3", U)
held = cell.stock(cytosol, "micall1_rab8a_gtp_ehd3", U)
parts: tuple[Component, ...] = (
    ThirdEhdRetention(first=pair, second=ehd3, pair=held).named("l01_micall1_ehd3"),
    Access(pool=ehd3).named("l01_endosomal_ehd3_access"),
    synthesis(ehd3, 0 * U / T, source=(
        "Optional endosomal EHD3 pulse, off by default. No Translation makes "
        "it yet. The free endosomal amount is unknown and not zero."
    )),
    degradation(ehd3, 0.05 / T, source=(
        "Assume a 20 T free lifetime, as for the other optional endosomal "
        "factors. The only loss of EHD3. Tubule-bound EHD3 is protected."
    )),
)
start: dict[Stock, Quantity] = {ehd3: 0 * U, held: 0 * U}
