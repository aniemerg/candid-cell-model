"""Q9GZV7 HAPLN2 (Bral1). The brain link protein that makes versican
V2 stay on hyaluronan.

UniProt Q9GZV7, by similarity to mouse: mediates a firm binding of
versican V2 to hyaluronic acid and may shape the hyaluronan matrix
of the central nervous system. PMID 12663660 (Spicer et al., J Biol
Chem 2003) places the four link protein genes beside the four
lectican genes and HAPLN2 expression in brain. Mouse: Oohashi et
al., Mol Cell Neurosci 2002, Bral1 with versican V2 at nodes of
Ranvier; Bekku et al., J Neurosci 2010, without Bral1 the nodal
matrix including versican V2 is not retained and conduction slows.

Physical interaction: one HAPLN2 joins a versican V2 already on a
ten-disaccharide hyaluronan footprint. Demonstrated change: the
aggregate is retained, which is the firm binding of the entry and
the loss of nodal versican in the knockout. Represented as a ternary
unit that loses its link protein five times more slowly than the
binary unit dissociates, on the aggrecan and versican V1 rules of
l02_acan and l02_hapln1_vcan. Nothing else is given to HAPLN2: no
signaling, no change in conduction.

Second mechanisms: free V2 is the only form that is lost here, so
the link protein lengthens the V2 lifetime in the matrix. Each
retained aggregate keeps ten hyaluronan repeats from the HAS1 pool
that aggrecan and versican V1 aggregates also draw on. With a V2
pulse and hyaluronan supplied, vary HAPLN2 and compare matrix V2,
free repeats and aggrecan:hyaluronan binary units. Count ten
repeats and one V2 in each bound unit and one HAPLN2 in each
ternary unit.

Absorbed or unresolved: V2 is a new stock, distinct from the V1 of
l02_adamts1, with no cleavage route yet, so its first-order loss
stands in for clearance and proteolysis of the free core. HAPLN2 is
not offered to V1 or aggrecan and HAPLN1 is not offered to V2;
cross-use is unknown here, not zero. Brevican and tenascin-R at the
node are not coupled. Central nervous system context, off without
the optional V2 and HAPLN2 supplies. No affinity is mapped to U.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_has1 import repeats
from runs.contributions.l02_hapln1_vcan import VersicanAggregate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class VersicanTwoAggregate(VersicanAggregate):
    source = (
        "UniProt Q9GZV7 and Bekku et al. 2010 for retention. Borrow "
        "the l02_acan numbers through l02_hapln1_vcan: 1/(U T) "
        "capture per footprint and per protein, 2 T binary residence "
        "and 10 T link retention, hyaluronan first and link loss "
        "before dissociation. The hyaluronan sharing policy stays "
        "with l02_acan. V2-specific constants are not set."
    )


v2 = cell.stock(cytosol, "matrix_versican_v2", U)
link = cell.stock(cytosol, "matrix_hapln2", U)
bound = cell.stock(cytosol, "matrix_versican_v2_ha", U)
retained = cell.stock(cytosol, "matrix_versican_v2_ha_hapln2", U)
parts: tuple[Component, ...] = (
    VersicanTwoAggregate(ha=repeats, core=v2, link=link, binary=bound,
                         ternary=retained).named("l05_versican_v2_ha_hapln2"),
    # Capture and loss draw on free V2 and on free HAPLN2; dissociation
    # and stabilization on the binary unit.
    Access(pool=v2).named("l05_versican_v2_access"),
    Access(pool=link).named("l05_hapln2_access"),
    Access(pool=bound).named("l05_versican_v2_ha_access"),
    synthesis(v2, 0 * U / T, source="Optional glial versican V2 secretion. No Translation makes it."),
    degradation(v2, 0.1 / T, source=(
        "Assume 10 T lifetime of free V2 in the matrix. Bound and "
        "linked units are protected."
    )),
    synthesis(link, 0 * U / T, source="Optional HAPLN2 secretion. No Translation makes it."),
    degradation(link, 0.1 / T, source="Assume 10 T lifetime of free link protein."),
)
start: dict[Stock, Quantity] = {v2: 0 * U, link: 0 * U, bound: 0 * U, retained: 0 * U}
