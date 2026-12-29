"""Q9BVA6 GO:0044603. FICD releases AMP and restores BiP activity
(doi:10.1038/nsmb.3337). Model only the mobilization interval for a
finite reserve. Count one previously attached AMP per inactive BiP.
Use the shared luminal nucleotide pools and return ADP after one
effective hydrolysis per capture. Phosphate and water are implicit.

Assume the supplied UGGT2-eligible cohort also exposes BiP-binding
sites. Hold these clients temporarily outside the reglucosylation
pool. Return them unchanged after exchange, without asserting folding
success. Use 1 T residence and unit turnover per T at unit inputs,
with two pool turnovers per T allowed for competing withdrawals."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import share, proportional
from runs.contributions.l10_adpgk import amp_er, atp_er, adp_er
from runs.contributions.l02_uggt2 import client


class BiPReserve(Component):
    source = __doc__
    ficd: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    bip: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    exchange = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    atp_access = share(atp, capacity=limit * atp, grant=proportional)
    client_access = share(client, capacity=limit * client, grant=proportional)
    reactivate = cycle(
        rate=activity * ficd * reserve,
        per_cycle=[spend(1, reserve), form(1, bip), form(1, amp)], publish_extent=True,
    )
    capture = cycle(
        rate=binding * bip * client * atp,
        per_cycle=[spend(1, bip), spend(1, client), spend(1, atp), form(1, bound), form(1, adp)],
        publish_extent=True,
    )
    release = cycle(rate=exchange * bound,
                    per_cycle=[spend(1, bound), form(1, bip), form(1, client)])


ficd = cell.stock(cytosol, "er_ficd_deampylase", U)
reserve = cell.stock(cytosol, "er_ampylated_bip", U)
bip = cell.stock(cytosol, "er_available_bip", U)
bound = cell.stock(cytosol, "er_bip_uggt2_client", U)
reaction = BiPReserve(
    ficd=ficd,
    reserve=reserve,
    bip=bip,
    bound=bound,
    client=client,
    atp=atp_er,
    adp=adp_er,
    amp=amp_er,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (ficd,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    ficd: 1 * U,
    reserve: 0 * U,
    bip: 0 * U,
    bound: 0 * U,
}
