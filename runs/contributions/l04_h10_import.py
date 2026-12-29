"""P07305, PMID 11824786. Apply H1-class import evidence
to translated H1.0. Share KPNB1:IPO7 with RPL4 and adopt its
one Ran-GTP release approximation. Count one KPNB1, IPO7 and
histone while loaded. Nuclear IPO7 remains inside on this pulse.
One H1.0 per supplied accessible nucleosome linker site, with
no additional histone core synthesis implied. Compare RPL4
entry and linker occupancy at fixed carrier and increasing
H1.0 message. Count released and chromatin-bound protein too.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_rpl4 as receptor
from runs.contributions.l04_h10_export import protein
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class LinkerImport(Component):
    source = "Match RPL4 loading and nuclear entry, 1 T each at unit available partner."
    pair: Stock = reads_amount(U)
    histone: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=binding * pair * histone,
                 per_cycle=[move(1, pair, loaded), spend(1, histone)])
    enter = cycle(rate=binding * loaded * ran,
                  per_cycle=[move(1, loaded, released), move(1, ran, returning), form(1, inside)],
                  publish_extent=True)


loaded = cell.stock(cytosol, "kpnb1_ipo7_h1_0", U)
released, site, bound = (cell.stock(nucleus, name, U) for name in (
    "imported_h1_0", "accessible_linker_sites", "h1_0_chromatosomes",
))
parts: tuple[Component, ...] = (
    Access(pool=protein).named("soluble_h1_0_access"),
    Access(pool=receptor.pair, ceiling=4 / T).named("kpnb1_ipo7_access"),
    LinkerImport(pair=receptor.pair, histone=protein, loaded=loaded, ran=receptor.ran_gtp,
                 returning=receptor.complexed, inside=receptor.inside, released=released),
    # Assume 1 T capture at unit available sites and 2 T residence.
    CapPartner(cap=site, partner=released, occupied=bound,
               association=1 / (U * T)).named("h1_0_linker_binding"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (loaded, released, site, bound)}
