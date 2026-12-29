"""PMID 11418604. Human PRP4K contacts CLK1 directly and
CLK1 phosphorylates its RS region in vitro. Model the encounter
in the nucleus, with no inferred change in activity after release.
Assume the bound kinases cannot simultaneously process SRSF1 or
U1-70K and PRP4K cannot engage a loose tri-snRNP until release.
Resolve one representative transfer. Lump rapid phosphate removal
by buffered phosphatase with product release, returning one Pi.
Compare equal CLK1 translation with capture enabled or disabled.
Count each complex toward both kinases, with loss only while free.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_clk1 as clk, l04_u46 as tri
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class ClkEncounter(Component):
    source = (
        "Borrow PRP4K:SRSF1 unit encounter and transfer times of "
        "0.5 T each. Allow 0.5/T independent dissociation without ATP."
    )
    kinase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * kinase * client,
                 per_cycle=[move(1, kinase, held), spend(1, client)])
    detach = cycle(rate=escape * held,
                   per_cycle=[move(1, held, kinase), form(1, client)])
    modify_reset = cycle(rate=transfer * held * atp,
                         per_cycle=[move(1, held, kinase), form(1, client), move(1, atp, adp), form(1, pi)],
                         publish_extent=True)


held = cell.stock(nucleus, "clk1_prp4k_rs_encounter", U)
parts: tuple[Component, ...] = (
    Access(pool=clk.active).named("free_nuclear_clk1_access"),
    Access(pool=held, ceiling=4 / T).named("clk1_prp4k_access"),
    ClkEncounter(kinase=clk.active, client=tri.kinase, held=held, atp=tri.atp_c, adp=tri.adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {held: 0 * U}
