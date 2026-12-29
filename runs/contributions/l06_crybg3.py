"""Q68DQ2 CRYBG3, isoform vlAKAP. A further anchor for the RII-alpha dimer.

PMID 25097019 (Burgers et al. 2015, Biochemistry; motif screen with
pull-down, fluorescence anisotropy and colocalization checks): a
previously unreported 330 kDa AKAP seen in heart tissue was
characterized biochemically as a PKA RII-alpha binder. UniProt names
it isoform vlAKAP of CRYBG3. That is a physical interaction. No
substrate, compartment-specific phosphorylation or change in cAMP
response has been shown for the anchored kinase, so none is assigned.

What occupancy does change here is the shared regulatory pool. Each
vlAKAP site holds one RII-alpha dimer of l12_wasf1, and a held dimer is
out of reach of RAC3-engaged WAVE1, WAVE2, ciliary AKAP14 and the
AKAIN1 blocker until release. Compare those four at matched RII-alpha
while vlAKAP varies. The number of binding helices per protein and the
anchoring location are not taken from the source: one site is one
dimer-binding equivalent.

PMID 35579278 EV2 Tab3 row 6393 gives a median 6.14e3 CRYBG3 copies in
primary human hepatocytes, all isoforms and forms together. It sets no
vlAKAP fraction and no U, so the site pool starts empty and is supplied
as a cardiac-context input.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_wasf1 import rii
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class VlakapAnchoring(TransContact):
    source = (
        "PMID 25097019, RII-alpha binding with no affinity transcribed. "
        "Assumed: 1:1 per dimer through the canonical docking groove, so "
        "exclusive with the other anchors, with the 1/(U T) capture and "
        "2 T residence of the borrowed contact class, matched to the "
        "WAVE1 and AKAIN1 scales so that anchors differ by supply alone."
    )


free = cell.stock(cytosol, "available_vlakap_sites", U)
held = cell.stock(cytosol, "vlakap_prkar2a_dimer", U)
parts: tuple[Component, ...] = (
    VlakapAnchoring(receptor=free, sites=rii, occupied=held).named("l06_vlakap_rii_alpha_anchor"),
    Access(pool=free).named("l06_vlakap_free_access"),
    synthesis(free, 0 * U / T, source="Optional cardiac vlAKAP supply. No Translation makes it yet."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime as for AKAIN1. Held form protected."),
)
# The held form counts once toward vlAKAP sites and once toward RII-alpha dimers.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
