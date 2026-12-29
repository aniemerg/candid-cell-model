"""Q16635 isoform 1, RHEA:67748 PMID 19700766. Resolve the
LPA + PG reaction, distinct from direct cardiolipin remodeling.
For the initial forward pulse assume 16:0/18:1 PG as in SERAC1,
sn-2 transfer to 1-palmitoyl LPA and little lysoPG. Both lipids
must reach IMS-facing tafazzin. Adopt rapid membrane exchange as
in l01_serac1 including PA return to the TAMM41 leaflet.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_serac1 import pg34
from runs.contributions.l03_crls1 import pa
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PgDonation(Component):
    source = "Borrow CRLS1 unit encounter scale. Assume suitable lipid packing and no chain preference."
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=k * enzyme * donor * acceptor,
                     per_cycle=[move(1, donor, lyso), move(1, acceptor, product)],
                     publish_extent=True)


active = cell.stock(matrix, "inner_membrane_tafazzin_iso1", U)
lpa = cell.stock(matrix, "inner_membrane_lpa_16_0", U)
lpg = cell.stock(matrix, "inner_membrane_lpg_16_0", U)
parts: tuple[Component, ...] = (
    PgDonation(enzyme=active, donor=pg34, acceptor=lpa, lyso=lpg, product=pa),
    # Transacylation here and ACP6 hydrolysis in l03_acp6 both draw on
    # the inner membrane LPA pool.
    Access(pool=lpa).named("l03b_inner_membrane_lpa_access"),
    synthesis(active, 0.05 * U / T, source="Assume balanced membrane delivery."),
    degradation(active, 0.05 / T, source="Borrow illustrative CRLS1 lifetime of 20 T."),
)
# Vary tafazzin at fixed LPA and PG. Three chains remain across
# two lipids. CRLS1 loses PG but may gain CDP-DAG via TAMM41.
start: dict[Stock, Quantity] = {active: 1 * U, lpa: 0 * U, lpg: 0 * U}
