"""Q96JB8 MPP4. PALS1 on CRB1 is the limiting site that recruits MPP4.

PMID 15914641 (Kantardzhieva et al. 2005, Invest Ophthalmol Vis Sci;
human and mouse retina, yeast two-hybrid, GST pull-down and
immunoprecipitation): MPP4 binds MPP5 (PALS1) directly, MPP5 recruits
MPP4 to the CRB1 complex, and the three colocalize at the outer
limiting membrane of photoreceptors. The abstract names no domains and
reports no knockout. PMID 19807924 in the entry concerns FasL SH3
partners and is not used.

One free MPP4 joins one apical CRB1-PALS1 pair (l05_crb1). The number
of such pairs limits recruitment: MPP4 has no site here without both
CRB1 at the surface and PALS1 on it. While MPP4 is on, the pair cannot
come apart, so MPP4 lengthens the stay of PALS1 on CRB1. That
stabilization is an assumption that follows from ordered release, not
a measured effect.

What moves: free PALS1, which CRB3 (l06_crb3) also takes, falls as
MPP4 holds more pairs, and free apical CRB1 falls with it. The pair
held by MPP4 is not counted as available to the PATJ bridge of
l02_patj. PATJ and MPP4 use different PALS1 regions in the literature
and may coexist. Mixed occupancy is left out to keep one state per
pair, so that exclusion is bookkeeping, not a claim of competition.

Off without MPP4, which starts at zero as a photoreceptor input.
Compare free PALS1, CRB3 capture and the PATJ bridge across MPP4 at a
matched CRB1 pulse. The held state counts once toward CRB1, PALS1 and
MPP4. The synaptic role named by the GO term is not modeled.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_crb1 import bound
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Mpp4Recruitment(TransContact):
    source = (
        "PMID 15914641, direct MPP4 to MPP5 binding and recruitment to "
        "CRB1. No affinity measured. Assumed 1:1 with the 1/(U T) "
        "capture and 2 T residence that l05_crb1 gives PALS1 on CRB1."
    )


mpp4, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_mpp4", "apical_crb1_pals1_mpp4",
))
parts: tuple[Component, ...] = (
    Mpp4Recruitment(receptor=mpp4, sites=bound, occupied=held).named("l06_mpp4_pals1_recruitment"),
    Access(pool=mpp4).named("l06_available_mpp4_access"),
    synthesis(mpp4, 0 * U / T, source="Optional photoreceptor MPP4 supply. No Translation makes it."),
    degradation(mpp4, 0.05 / T, source="Assumed 20 T free scaffold lifetime. Recruited form protected."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
