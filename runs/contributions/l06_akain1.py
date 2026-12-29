"""P0CW23. At matched RII-alpha dimer vary AKAIN1 and compare the
RII-alpha held on RAC3-engaged WAVE1, on WAVE2 and moving to the
ciliary AKAP14 site. AKAIN1 is a 69-residue RII binder with no
targeting part of its own, so each RII-alpha dimer it holds is one
dimer no anchor can take. One AKAIN1 per dimer, both returned on
release. Neural context. Binding only: no kinase transfer and no
change of cAMP response is assigned to the held dimer.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_wasf1 import rii
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AnchorSiteBlock(TransContact):
    source = (
        "PMID 25653177 (Fukuda and Aizawa 2015, cultured cells and "
        "binding assays) AKAIN1 binds PKA through RII subunits and "
        "can block AKAP-mediated localization. UniProt P0CW23: "
        "specific for PRKAR2A and PRKAR2B, with a predicted "
        "amphipathic helix as the RII-alpha binding site, preferential "
        "neural expression. No affinity is taken from either. "
        "Assumed: the helix takes the same docking groove as an AKAP, "
        "so binding is 1:1 per dimer and exclusive with anchoring, "
        "with 1/(U T) capture and 2 T residence from the borrowed "
        "contact class, matched to the WAVE1 anchoring scales. "
        "PRKAR2B has no stock yet and is left out, not set to zero."
    )


# Owned here: free AKAIN1 and its RII-alpha-held form. The RII-alpha
# dimer keeps its owner (l12_wasf1) and its one policy (l01_wasf2).
free = cell.stock(cytosol, "available_akain1", U)
held = cell.stock(cytosol, "akain1_prkar2a_dimer", U)
parts: tuple[Component, ...] = (
    AnchorSiteBlock(receptor=free, sites=rii, occupied=held).named("l06_akain1_rii_alpha_block"),
    Access(pool=free).named("l06_akain1_free_access"),
    synthesis(free, 0 * U / T, source="Optional neural AKAIN1 supply. No Translation makes it yet."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime. Held form protected."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
