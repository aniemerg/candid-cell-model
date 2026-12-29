"""PMIDs 28479321 and 32491969. Human mitotic SKA3 phosphorylation
and NDC80 association. Vary SKA3 at fixed SKA1:2 pairs and CDK1.
Compare bare KMN loss and clathrin bridge loading. Count two of each
Ska chain per hexamer and one engaged KMN per occupied site.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_knl import attached
from runs.contributions.l06_ireb2 import pair, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SkaRecruitment(Component):
    source = (
        "Assume one limiting CDK1 transfer per SKA3 with other sites "
        "permissive. Resolve priming before final pairing for accounting. "
        "Borrow CDK1 1 T transfer and bridge 1 T capture at unit inputs, "
        "2 T residence. Assume transient protection from attachment loss "
        "and spatial partition from clathrin during occupancy."
    )
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    hexamer: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    prime = cycle(rate=transfer * kinase * chain * atp,
                  per_cycle=[move(1, chain, marked), move(1, atp, adp)])
    assemble = cycle(rate=capture * marked * partners,
                     per_cycle=[move(1, marked, trimer), spend(1, partners)])
    pair_up = cycle(rate=capture * trimer * trimer / 2,
                    per_cycle=[spend(2, trimer), form(1, hexamer)])
    dock = cycle(rate=capture * hexamer * site,
                 per_cycle=[move(1, hexamer, occupied), spend(1, site)], publish_extent=True)
    leave = cycle(rate=release * occupied,
                  per_cycle=[move(1, occupied, hexamer), form(1, site)])


chain, marked, partners, trimer, hexamer, occupied = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_ska3", "primed_ska3", "ska1_ska2_pair", "primed_ska_trimer", "primed_ska_hexamer", "kmn_ska",
    )
)
parts: tuple[Component, ...] = (
    SkaRecruitment(kinase=pair, atp=atp_c, adp=adp_c, chain=chain, marked=marked, partners=partners,
                   trimer=trimer, hexamer=hexamer, site=attached, occupied=occupied),
    # The hexamer pool gained a second consumer: l02b_ska_aurora takes
    # dockable hexamers into an Aurora-marked state (PMID 22371557).
    # The finite proportional ceiling is declared once, here in the
    # owner's file, so KMN docking and Aurora marking share the pool
    # instead of drawing on it independently.
    Access(pool=hexamer).named("l01_ska3_hexamer_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
