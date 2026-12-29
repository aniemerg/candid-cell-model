"""Q9BRR9 ARHGAP9. One GAP shared between CDC42-GTP and RAC1-GTP.

PMID 11396949 (Furukawa et al., Biochem Biophys Res Commun 2001,
recombinant GAP domain and hematopoietic cells): ARHGAP9 stimulates
GTP hydrolysis on Cdc42 and Rac1, with less activity on RhoA, and is
expressed mainly in blood cell lineages. Supply is therefore off by
default and the route exists in a supplied hematopoietic cohort.

Recruited partner: either GTP-loaded switch, held one per GAP until
it escapes or is hydrolyzed. Because both draw on the same free GAP,
a RAC1 load slows CDC42 inactivation and the reverse. Second steps:
CDC42-GTP of l11_fgd5 left for N-WASP and Arp2/3 delivery and Par
capture, and RAC1-GTP of l11_armus left for PAK3, WAVE and its other
effectors. At equal CDC42 and RAC1 pulses vary ARHGAP9 and compare
both GTP pools and branch recruitment. Each turnover returns one
GDP-bound switch and one phosphate. A held switch is GTP-loaded and
unavailable to effectors. GAP is conserved over free + both held
forms + loss.

Borrowed or assumed: the l05_arhgap19 encounter, capture 2/(U T),
escape and catalysis 1/T, equal for both substrates because the
source gives no rate ratio. RhoA is left out as the weaker substrate.
Docking of MAP kinases on the WW domain reported elsewhere is not
modeled. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l11_fgd5 as cdc
from runs.contributions.l05_arhgap19 import CorticalEncounter
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_kalrn import inactive as rac_gdp, phosphate_c, rac as rac_gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SharedGapEncounter(CorticalEncounter):
    source = (
        "PMID 11396949 GAP activity on Cdc42 and Rac1. Borrow the "
        "ARHGAP19 encounter scales, giving a dilute slope of 1/(U T) "
        "like ARHGAP31 in l01_cdgap. One switch per GAP."
    )


gap = cell.stock(cytosol, "free_arhgap9", U)
held_cdc42 = cell.stock(cytosol, "arhgap9_cdc42_gtp", U)
held_rac1 = cell.stock(cytosol, "arhgap9_rac1_gtp", U)
parts: tuple[Component, ...] = (
    SharedGapEncounter(available=gap, rho=cdc.gtp, held=held_cdc42, resting=cdc.gdp,
                       pi=phosphate_c).named("l05_arhgap9_cdc42"),
    SharedGapEncounter(available=gap, rho=rac_gtp, held=held_rac1, resting=rac_gdp,
                       pi=phosphate_c).named("l05_arhgap9_rac1"),
    *(Access(pool=x).named("l05_arhgap9_access_" + label) for x, label in (
        (gap, "free"), (held_cdc42, "cdc42"), (held_rac1, "rac1"),
    )),
    synthesis(gap, 0 * U / T, source=(
        "Assumed. No Translation exists. Off outside a supplied "
        "hematopoietic cohort."
    )),
    degradation(gap, 0.1 / T, source="Assume 10 T free lifetime, as for active ARHGAP31."),
)
start: dict[Stock, Quantity] = {gap: 0 * U, held_cdc42: 0 * U, held_rac1: 0 * U}
