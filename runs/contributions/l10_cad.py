"""Human-GEM MAR04034. Feedback on channelled carbamoyl phosphate.

Keep the two ATP charges, bicarbonate and glutamine costs in l01_aspg,
where channelled product goes directly through aspartate transfer and
cyclization. UTP occupancy blocks this entry and retains the DHO domain
on free carbamoyl aspartate. Thus DHODH can still receive dihydroorotate
from pre-existing intermediates. Count bound UTP in nucleotide totals.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_aspg import cad, dho
from runs.contributions.l05_cad import carbamoyl
from runs.contributions.l06_tpk1 import utp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CadFeedback(Component):
    source = (
        "doi:10.1038/35002111, mammalian CPS II inhibition by UTP before "
        "MAPK stimulation. Assume one ligand per CAD site, 1 U midpoint, "
        "1 T protected dwell. Assume unchanged DHO domain coefficients "
        "from l05_cad during occupancy."
    )
    sites: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    open_chain: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    inhibit = cycle(rate=association * sites * inhibitor,
                    per_cycle=[spend(1, sites), spend(1, inhibitor), form(1, held)])
    restore = cycle(rate=release * held,
                    per_cycle=[spend(1, held), form(1, sites), form(1, inhibitor)])
    close_ring = cycle(rate=activity * held * open_chain,
                       per_cycle=[move(1, open_chain, ring)], publish_extent=True)
    hydrolyze = cycle(rate=activity * held * ring,
                      per_cycle=[move(1, ring, open_chain)], publish_extent=True)


held = cell.stock(cytosol, "cad_utp_inhibited", U)
feedback = CadFeedback(sites=cad, inhibitor=utp, held=held, open_chain=carbamoyl, ring=dho)
parts: tuple[Component, ...] = (
    feedback, Access(pool=cad).named("free_cad_access"),
    Access(pool=carbamoyl).named("carbamoyl_aspartate_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
