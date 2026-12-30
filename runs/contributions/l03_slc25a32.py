"""Q9H2D1 RHEA:76535. Follow FAD on the matrix side of SLC25A32.

PMID 35727412 mouse mitochondrial uptake supports an inward FAD
route. Use net entry into a depleted pool. Counter-substrate identity
and coupling unresolved. Assume rapid outer membrane access without
claiming obligatory uniport or parallel folate import. Cytosolic FLAD1
(EC 2.7.7.2) competes with BLVRB for RFK product. Supply a finite apo
D2HGDH cohort in addition to its existing mature background supply.
One FAD per gained catalytic site, retained until enzyme retirement.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l03_d2hgdh import active as holo
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l08_riboflavin import fmn
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FlavinDelivery(Component):
    source = (
        "Use the RFK pulse timescale. Assume dilute FMN adenylylation "
        "and apo loading with 1 T residence at unit partners. Choose "
        "1 U apparent FAD midpoint and 1/T maximal carrier turnover. "
        "PMID 31349060 establishes FAD dependence of human D2HGDH."
    )
    synthase: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    fmn: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    ligation = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(
        rate=ligation * synthase * fmn * atp,
        per_cycle=[spend(1, fmn), spend(1, atp), form(1, outside), form(1, ppi)],
        publish_extent=True,
    )
    transport = flow(source=outside, target=inside,
                     rate=turnover * carrier * outside / (1 * U + outside), publish_total=True)
    load = cycle(rate=binding * inside * apo,
                 per_cycle=[spend(1, inside), spend(1, apo), form(1, holo)], publish_extent=True)


synthase = cell.stock(cytosol, "active_flad1", U)
carrier = cell.stock(matrix, "active_slc25a32", U)
outside = cell.stock(cytosol, "fad", U)
inside = cell.stock(matrix, "fad", U)
apo = cell.stock(matrix, "apo_d2hgdh", U)
route = FlavinDelivery(synthase=synthase, carrier=carrier, fmn=fmn, atp=atp_c, ppi=ppi,
                        outside=outside, inside=inside, apo=apo, holo=holo)
parts: tuple[Component, ...] = (
    route,
    *(part for e in (carrier, synthase) for part in (
        synthesis(e, 0.1 * U / T, source="Balance 1 U active protein after delivery."),
        degradation(e, 0.1 / T, source="Borrow RFK lifetime of 10 T."),
    )),
)
start: dict[Stock, Quantity] = {
    carrier: 1 * U, synthase: 1 * U, outside: 0 * U, inside: 0 * U, apo: 0 * U,
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=outside).named("bl_l03_slc25a32_outside_access"),
)
