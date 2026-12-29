"""PMID 19864458. MICAL-L1 links EHD1 and Rab8A on tubular
recycling endosomes and supports transferrin recycling in HeLa.
Compare surface TFRC return and centriolar EHD1 allocation with
variable PS exposure at fixed MICALL1. Count one GTP-Rab8A and
one scaffold per pair, plus one EHD1 per ternary. Reuse the same
apo-TF cargo as the free Rab8A route without another iron release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_micall1 import adapter
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_atp8a1 import bound
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_tbc1d17 import active, waiting, tfrc, apo, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TubuleScaffold(SkaPairing):
    source = (
        "Assume 1:1 encounters at 1/(U T), 2 T residence. Resolve "
        "Rab8A-GTP capture before PS-associated EHD1 retention. "
        "Allow GAP action only on unengaged Rab8A."
    )


class TubuleReturn(Component):
    source = (
        "Assume one EHD1 ATPase cycle per effective cargo unit "
        "returned, buffering water and pooling downstream fusion. "
        "Assume 1/T per ternary at unit ATP and cargo, with both "
        "Rab8A and EHD1 retained between remodeling events."
    )
    complex_pool: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    recycle = cycle(rate=turnover * complex_pool * cargo * atp,
                    per_cycle=[move(1, cargo, receptor), form(1, ligand),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


pair = cell.stock(cytosol, "micall1_rab8a_gtp", U)
loaded = cell.stock(cytosol, "micall1_rab8a_gtp_ehd1", U)
parts: tuple[Component, ...] = (
    TubuleScaffold(first=adapter, second=active, pair=pair).named("micall1_rab8a"),
    TubuleScaffold(first=pair, second=bound, pair=loaded).named("micall1_ehd1"),
    Access(pool=adapter).named("micall1_free_access"),
    Access(pool=pair).named("micall1_rab8a_access"),
    Access(pool=bound).named("endosomal_ehd1_access"),
    TubuleReturn(complex_pool=loaded, cargo=waiting, receptor=tfrc, ligand=apo,
                 atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {pair: 0 * U, loaded: 0 * U}
