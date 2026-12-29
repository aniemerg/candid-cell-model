"""Q9H1Z9 TSPAN10. An ADAM10 escort that ends in late endosomes, not at the surface.

PMID 23091066 (Dornier et al. 2012, J Cell Biol; human cells and
Drosophila): the six human TspanC8 tetraspanins, TSPAN10 among them,
interact directly with ADAM10 and regulate its exit from the ER, and
four of them regulate its surface level. The abstract does not name
the four or say where the other two send the enzyme. That TSPAN10 and
TSPAN17 hold ADAM10 in a late endosomal compartment is recalled from
the body of that paper, not re-read, and agrees with the GO IDA
annotation of TSPAN10 to protein localization to an organelle from the
same source. PMID 37516108 (Lipper et al. 2023, Cell) resolves the
contact for TSPAN15 only.

Physical interaction: ER TSPAN10 pairs with pro-ADAM10 from the cohort
that l06_tspan33 declared, leaves through shared COPII capacity and is
delivered to a late endosomal pair. Consequence that follows from
occupancy and route: each ADAM10 escorted by TSPAN10 is one that
TSPAN33 does not bring to the surface pool (l05_mir449), so surface
sheddase supply falls as ER TSPAN10 rises at a matched cohort.
No change in ADAM10 catalytic rate, and no substrate cut inside the
endosome, is demonstrated for TSPAN10. None is modeled.

l05_tspan17 treats TSPAN17 as a surface partner. That module is left
unchanged. All inputs are zero by default. Compare surface ADAM10
arrivals and N-cadherin or NOTCH1 processing across ER TSPAN10 and ER
TSPAN33 at a matched pro-ADAM10 pulse. One TSPAN10 and one ADAM10 are
counted in every paired state. Prodomain removal on the way is pooled
into transit, as in l06_tspan33.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l06_tspan33 import client
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndosomalEscort(Component):
    source = (
        "PMID 23091066 for ER binding and escort, with no kinetics. "
        "Assumed: irreversible 1/(U T) pairing in the ER, equal to the "
        "TSPAN33 pairing in l06_tspan33, so the two escorts split the "
        "pro-ADAM10 cohort by supply alone. No isoform preference is known."
    )
    chaperone: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    escort = cycle(rate=pairing * chaperone * client,
                   per_cycle=[spend(1, chaperone), spend(1, client), form(1, pair)],
                   publish_extent=True)


class EndosomalDelivery(Component):
    source = (
        "Late endosomal destination recalled from PMID 23091066. Route "
        "and rate are not measured. Assumed: a single first-order step "
        "from the Golgi at the 0.5/T of the l11_copii surface dispatch, "
        "with no passage through the surface pool and no return from the "
        "endosome."
    )
    arrived: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    dispatch = parameter(0.5 / T, nonnegative=True)
    sort = flow(source=arrived, target=retained, rate=dispatch * arrived, publish_total=True)


chaperone, pair, loaded, outbound, golgi, retained = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_tspan10", "er_tspan10_pro_adam10", "copii_tspan10_pro_adam10",
        "outbound_tspan10_pro_adam10", "golgi_tspan10_adam10", "late_endosome_tspan10_adam10",
    )
)
parts: tuple[Component, ...] = (
    EndosomalEscort(chaperone=chaperone, client=client, pair=pair).named("l06_tspan10_adam10_escort"),
    coat.Budding(cargo=pair, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("l06_tspan10_adam10_export"),
    EndosomalDelivery(arrived=golgi, retained=retained).named("l06_tspan10_adam10_sorting"),
    synthesis(chaperone, 0 * U / T, source="Optional ER TSPAN10 input. No Translation makes it."),
    degradation(chaperone, 0.05 / T, source="Borrow the 20 T free lifetime used for TSPAN15 and TSPAN33."),
    degradation(retained, 0.05 / T,
                source="Assumed 20 T lifetime of the endosomal pair, lost together toward the lysosome."),
    Access(pool=chaperone).named("l06_er_tspan10_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
