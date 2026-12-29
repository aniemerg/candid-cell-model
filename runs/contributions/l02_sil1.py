"""Q9H173 PMID 12356756. Resolve a SIL1-dependent exchange path
on BiP carrying a UGGT2 client. Existing l05_ficd.release is the
parallel background, set its exchange coefficient to zero to isolate
SIL1. ADP was credited on client capture. Keep subsequent ATP
hydrolysis at the next client capture or SEC62 transport event.
Do not issue a second ADP or deplete ATP during nucleotide exchange.
Compare proapelin entry at fixed BiP and unfolded client inputs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_ficd import bip, bound, client, atp_er
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SilExchange(Component):
    source = (
        "Assume one SIL1 per BiP-client complex. Use unit encounter "
        "and match 1/T basal release at 1 U ATP, with a provisional "
        "1 U half-response for rapid ATP rebinding. Ignore time "
        "between release and ATP dissociation from idle BiP."
    )
    free: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    engage = cycle(rate=association * free * substrate,
                   per_cycle=[move(1, substrate, intermediate), spend(1, free)])
    release = cycle(rate=turnover * intermediate * atp / (half + atp),
                    per_cycle=[move(1, intermediate, restored), form(1, free), form(1, cargo)],
                    publish_extent=True)


free = cell.stock(cytosol, "er_sil1", U)
held = cell.stock(cytosol, "er_sil1_bip_client", U)
# PMID 29449567 primary hepatocyte total half-lives, applied to
# free luminal SIL1 on l02_dnajc3 10 min/T scale. Protect bound SIL1.
loss = 0.693147 / (0.5 * (16.714 + 16.088) * 6 * T)
parts: tuple[Component, ...] = (
    SilExchange(free=free, substrate=bound, intermediate=held, restored=bip, cargo=client, atp=atp_er),
    Access(pool=bound).named("bip_client_release_access"),
    Access(pool=free).named("sil1_access"),
    synthesis(free, loss * U, source="Assume unit free SIL1 before capture."),
    degradation(free, loss, source="Hepatocyte proxy for free protein."),
)
start: dict[Stock, Quantity] = {free: 1 * U, held: 0 * U}
