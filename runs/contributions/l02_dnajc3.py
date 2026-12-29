"""Q13217. Does P58 occupancy delay access of ER clients to UGGT2?

PMC2580781 finds preferential binding of unfolded model clients and
BiP-driven dissociation. Assume a shared exposed class with l05_ficd
and productive transfer on ATP hydrolysis. The BiP client can return
for another round. No forced folding or ERAD commitment. ER lumen
only, with cytosol as index. Buffer phosphate as in direct capture.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_ficd import bip, bound, client, atp_er, adp_er
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class P58Transfer(Component):
    source = "Match direct BiP encounter at unit amounts and allow spontaneous escape over 5 T."
    free: Stock = reads_amount(U)
    open_client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    accepted: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * free * open_client,
                 per_cycle=[spend(1, free), move(1, open_client, held)])
    escape = cycle(rate=release * held,
                   per_cycle=[form(1, free), move(1, held, open_client)])
    deliver = cycle(rate=transfer * held * acceptor * atp,
                    per_cycle=[form(1, free), move(1, held, accepted),
                               spend(1, acceptor), move(1, atp, adp)], publish_extent=True)


free = cell.stock(cytosol, "er_available_dnajc3", U)
held = cell.stock(cytosol, "er_dnajc3_uggt2_client", U)
# Mathieson PMID 29449567 Data 2 row 1282, primary human hepatocytes,
# total DNAJC3 66.085 and 60.343 h. Apply mean to free pool only,
# borrowing 10 min/T from l03_slc25a13 for this sensitivity setting.
loss = 0.693147 / (63.214 * 6)
parts: tuple[Component, ...] = (
    Access(pool=free).named("dnajc3_free_access"),
    Access(pool=held).named("dnajc3_bound_access"),
    P58Transfer(free=free, open_client=client, held=held, acceptor=bip,
                accepted=bound, atp=atp_er, adp=adp_er),
    synthesis(free, loss * U / T, source="Assume balanced ER input at unit free stock."),
    degradation(free, loss / T, source="Hepatocyte proxy as above."),
)
# Compare reglucosylation at fixed reserve with and without transfer.
# Count held once toward both DNAJC3 and client, never toward BiP.
start: dict[Stock, Quantity] = {free: 1 * U, held: 0 * U}
