"""Replace intact adaptor input with free ER subunits. Vary SEC63 at
fixed SEC62. Compare SEC61 demand, ER ATP use and Golgi proapelin.
Each free or engaged adaptor retains one allotment of each subunit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_sec62 import adaptor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SecPair(Component):
    source = (
        "Q9UGP8, PMID 22375059 and PMID 29719251. For the existing "
        "preproapelin cohort assume one SEC62 and one SEC63 per active "
        "adaptor, stable through repeated use. Borrow SEC61 assembly "
        "1 T delay at unit stocks. Membrane handles use the cytosolic "
        "surface ledger. Paired turnover remains in l05_sec62."
    )
    receptor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=binding * receptor * partner,
                     per_cycle=[move(1, receptor, complete), spend(1, partner)], publish_extent=True)


sec62 = cell.stock(cytosol, "er_free_sec62", U)
sec63 = cell.stock(cytosol, "er_free_sec63", U)
assembly = SecPair(receptor=sec62, partner=sec63, complete=adaptor)
parts: tuple[Component, ...] = (assembly, *(
    rule for stock, name in ((sec62, "free_sec62"), (sec63, "free_sec63")) for rule in (
        Access(pool=stock).named(name + "_access"),
        synthesis(stock, 0 * U / T, source="Optional subunit supply to ER membrane."),
        degradation(stock, 0.05 / T, source="Borrow 20 T adaptor lifetime, no hours conversion."),
    )
))
start: dict[Stock, Quantity] = {sec62: 0 * U, sec63: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_sec62 = measured_lifetime("SEC62", sec62)
parts = life_sec62.renew(parts)
start.update(life_sec62.start)


life_sec63 = measured_lifetime("SEC63", sec63)
parts = life_sec63.renew(parts)
start.update(life_sec63.start)
