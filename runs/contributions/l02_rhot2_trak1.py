"""UPB-Q8IXI1-Q9UPV9. GTP-loaded RHOT2 also holds TRAK1, so the two
adaptors compete for Miro2 and TRAK1 leaves its other routes.

PMID 16630562 (Fransson et al. 2006, Biochem Biophys Res Commun;
cultured cells): Miro-1 and Miro-2 on the mitochondrial outer
membrane bind both OIP106 (TRAK1) and GRIF-1 (TRAK2), linking
mitochondria to the microtubule transport machinery. l03_rhot2_gtp
took the TRAK2 half of that result and noted the OIP106 half beside
it; this is that half. No affinity, run length or rate is in the
paper.

Coded here: one GTP-loaded RHOT2 of l03_rhot2_gtp holds one TRAK1
from the single endosomal TRAK1 pool of l12_trak1, and the held
adaptor boards one mobile kinesin-1 for an outward run on shared
track, with calcium arrest through the EF hands, exactly as the
TRAK2 arm does.

What other mechanisms see: TRAK1 on Miro2 is not available for
Hrs-dependent EGFR sorting in l12_trak1 or for loading kinesin onto
RHOT1 in l01b_kif5c_trak1, so Miro2 supply lowers both; GTP-loaded
RHOT2 holding TRAK1 is not holding TRAK2, so the two adaptors
compete for one charged pool; and each run spends a mobile kinesin-1
and one cytosolic ATP budget unit. The kinesin-1 pool had no
allocation policy though several routes spend it, so one is added
with its owner in l01_syne4.

Assumed: one TRAK1 per charged RHOT2 with the same 1/(U T) encounter
and 2 T residence the TRAK2 arm borrows, equal affinity for the two
adaptors, and GTP protected while an adaptor is held. Whether one
Miro2 can hold both adaptors at once is unknown here, not zero; this
treats the site as one. Hepatocyte RHOT2 1.77e5 copies per cell
(PMID 35579278, row 7108) and half-lives 63.317 and 61.345 h (PMID
29449567, Data 2 row 3983) are whole-cell values, not mapped to U or
to T; RHOT2 loss stays with l03_rhot2. RHOT2 is an optional pulse
starting at zero, so the default cell is unchanged.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_syne4 import mobile
from runs.contributions.l03_rhot2_gtp import Miro2Adaptor, Miro2Run, charged
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_trak1 import trak
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Miro2Trak1(Miro2Adaptor):
    source = (
        "PMID 16630562, qualitative Miro-2 binding of OIP106. One "
        "TRAK1 per GTP-loaded RHOT2, with the encounter and residence "
        "the TRAK2 arm of l03_rhot2_gtp assumes. Equal affinity for "
        "the two adaptors is assumed, not measured."
    )


held, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "outer_membrane_rhot2_trak1", "rhot2_trak1_kinesin1",
))
parts: tuple[Component, ...] = (
    Miro2Trak1(first=charged, second=trak, pair=held).named("l02_rhot2_gtp_trak1_binding"),
    Miro2Run(held=held, motor=mobile, loaded=loaded, track=polymer, brake=calcium,
             atp=atp_c, adp=adp_c, pi=phosphate_c).named("l02_rhot2_trak1_kinesin_run"),
    Access(pool=held).named("l02_rhot2_trak1_access"),
    Access(pool=loaded).named("l02_rhot2_trak1_kinesin_access"),
)
# Held and loaded each count one RHOT2 with its GTP and one TRAK1;
# loaded also one kinesin-1. Compare Miro2 runs on either adaptor and
# endosomal EGFR arrival as the charged RHOT2 pulse varies.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
