"""Human-GEM MAR06385. PMID 12925779 CHOlec8 and human
intestinal cells support ER retention of UDP-galactose transporter
by ceramide galactosyltransferase. Use a conditional retained cohort
separate from Golgi SLC35A2. Represent access through rapid UGT8
association, ignoring sequestration of UGT8 catalytic capacity.

Vary UGT8 at equal cytosolic donor and ER UMP. Compare GalCer and
Golgi donor delivery. Each ER uptake returns one cytosolic UMP.
UGT8 releases UDP to l02_uggt2 ENTPD5, regenerating luminal UMP.
Count both nucleotide pools with transferase and other exchange fluxes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_uggt2 import ump_er
from runs.contributions.l03_gale import galactose, ump
from runs.contributions.l05_ugt8 import active as ugt8, donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RetainedDonorExchange(Component):
    source = (
        "Assume the fraction competent for ER exchange reaches half "
        "at 1 U UGT8. Borrow Golgi SLC35A2 low-occupancy exchange "
        "coefficient 1/(U² T) under initial inward donor drive."
    )
    carrier: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * U * T), nonnegative=True)
    _retained = carrier * partner / (half + partner)
    exchange = cycle(
        rate=activity * _retained * cyt * counter,
        per_cycle=[move(1, cyt, lumen), move(1, counter, exported)], publish_extent=True,
    )


carrier = cell.stock(cytosol, "er_available_slc35a2", U)
route = RetainedDonorExchange(carrier=carrier, partner=ugt8, cyt=galactose, lumen=donor,
                              counter=ump_er, exported=ump)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional ER cohort with separate Golgi supply."),
    degradation(carrier, 0.05 / T, source="Borrow Golgi SLC35A2 20 T residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
