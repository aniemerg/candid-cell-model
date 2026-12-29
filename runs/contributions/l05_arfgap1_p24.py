"""Q8N6T3 ARFGAP1. Golgi p24 cargo restrains the common ARFGAP1 pool.

UniProt Q8N6T3, by similarity to the rodent protein Q62848: GAP for
ARF1, needed for coat dissociation from Golgi-derived vesicles;
interacts with KDELR1 and TMED2, and TMED2 inhibits the GAP
activity. Primary support in rodent and cell-free systems: Goldberg,
Cell 2000, p24 tail peptides slow coatomer-dependent GTP hydrolysis
on ARF1; Lanoix et al., J Cell Biol 2001, p24 tails inhibit ARFGAP1
and so favour cargo sorting into COPI carriers. PMID 22423108 is the
packet's GO reference for GAP activity. Human conservation assumed.

Already in the cell: l11_p24 owns Golgi-active ARFGAP1 at 1 U and
uses it to uncoat tethered p24 carriers; l11_arl1 and l11_ap2_arf6
draw the same pool to reset ARL1 and ARF6. Step added: Golgi p24
dimers of l11_p24 hold ARFGAP1 in a restrained, inactive state.
Partner held: ARFGAP1, by cargo. Second step: restrained GAP is
unavailable for uncoating, ARL1 reset and ARF6 handoff, so a Golgi
p24 load slows all three, and the GAP returns as p24 leaves the
Golgi in COPI carriers. With a Golgi p24 dimer pulse compare free
ARFGAP1, tethered carriers awaiting uncoating and ARL1-GTP, with and
without this restraint. ARFGAP1 is conserved over free + restrained
+ its ARL1 and ARF6 holds apart from supply and loss.

p24 is read and not counted in the restrained state. TMED2 is 1.4e6
copies per hepatocyte (PMID 35579278, EV2 Tab3 row 5787, whole
cell, not mapped to U) and ARFGAP1 was not quantified there, so p24
is taken to be in excess and is not made limiting by the GAP, the
same absorption l11_notch_tmed2 makes. With no Golgi p24 dimers the
cell is as before.

Absorbed or unresolved: the restrained GAP is fully inactive, a
limiting case of partial inhibition. Coatomer in the inhibited
complex, KDELR1 recruitment of the GAP, membrane curvature sensing
and the lipid effects in the entry are not modeled. The reported
LRRK2 interaction of the packet reference is not used. Rates are
assumed model scales. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l11_p24 import cargo as p24, gap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CargoRestraint(Component):
    source = (
        "UniProt Q8N6T3 (by similarity), Goldberg 2000 and Lanoix et "
        "al. 2001. No affinity is taken. Assume 1/(U T) capture by "
        "Golgi p24 dimers and 2 T residence, the scales of the "
        "l11_arl1 hold on the same GAP. p24 is read and retained."
    )
    cargo: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    restrained: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    hold = flow(source=free, target=restrained, rate=binding * cargo * free, publish_total=True)
    free_again = flow(source=restrained, target=free, rate=release * restrained)


restrained = cell.stock(cytosol, "golgi_p24_restrained_arfgap1", U)
# Free ARFGAP1 keeps the share policy of l11_ap2_arf6. The restrained
# state has one draw, its release.
parts: tuple[Component, ...] = (
    CargoRestraint(cargo=p24, free=gap, restrained=restrained).named("l05_p24_arfgap1_restraint"),
)
start: dict[Stock, Quantity] = {restrained: 0 * U}
