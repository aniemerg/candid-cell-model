"""Optional insulin-responsive NOS1 cohort with local NO feedback.
Compare CYGB nitrate and arginine use at low calcium.
Count dimers across both forms and retirement, two phosphates retired
per marked dimer, and the same NO:citrulline ratio in either form.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_brf1_akt import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions import l11_nos1 as nos
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class NosSensitization(Component):
    source = (
        "PMID 22576624 insulin and NO effects on rat GH3 nNOS S1412 "
        "marking. PMC6672118 neuronal Akt-dependent activation suggests "
        "reduced calcium dependence. Assume human counterpart on each "
        "subunit with AKT1 upstream, no human site assignment. Lump "
        "two modifications at half the unit-input AKT1 rate. Assume "
        "local NO halves marking at 1 U without inhibiting other AKT "
        "clients. Select 0.5 U calcium midpoint versus 1 U unmarked, "
        "same RHEA:19897 chemistry and limiting turnover. No reversal "
        "in this short pulse. Water, protons and CaM buffered."
    )
    kinase: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    arg: Stock = reads_amount(U)
    cit: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    o2: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    mark = parameter(0.5 / (U * U * T), nonnegative=True)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    sensitize = cycle(rate=mark * kinase * dimer * atp * (1 * U) / (1 * U + product),
                      per_cycle=[move(1, dimer, modified), move(2, atp, adp)], publish_extent=True)
    produce = cycle(rate=activity * modified * arg * reduced * o2 * ca / (0.5 * U + ca),
                    per_cycle=[move(2, arg, cit), move(3, reduced, oxidized), spend(4, o2), form(2, product)],
                    publish_extent=True)


marked = cell.stock(cytosol, "akt_marked_nos1_dimer", U)
parts: tuple[Component, ...] = (
    Access(pool=nos.enzyme).named("nos1_marking_or_loss"),
    NosSensitization(kinase=active, dimer=nos.enzyme, modified=marked, atp=atp_c, adp=adp_c,
                     ca=nos.calcium, arg=nos.arginine, cit=nos.citrulline, reduced=nos.nadph,
                     oxidized=nos.nadp, o2=nos.oxygen, product=nos.nitric_oxide),
    degradation(marked, 0.1 / T, source="Match mature NOS1 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
