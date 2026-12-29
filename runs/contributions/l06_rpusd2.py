"""Supply a distinct uncharged U34-bearing Ile cohort in place of
part of the generic input. IARS1 and RPUSD2 compete for free RNA.
Merge histories at charging. After delivery recycled tRNA returns to
the generic pool, outside this first-pass marking opportunity.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_iars1 as ile
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class WobbleIsomerization(Component):
    source = (
        "Q8IZ73, PMID 41136621 HCT116 mapping and PMID 41698914. "
        "Restrict to eligible cytosolic Ile U34. Assume access after "
        "export. Borrow RPUSD1 1/(U T) capture and 1/T turnover. "
        "Isomerization requires no methyl donor. Assume equal charging "
        "after release and no downstream codon preference."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=encounter * enzyme * substrate,
                 per_cycle=[move(1, substrate, occupied), spend(1, enzyme)])
    release = cycle(rate=turnover * occupied,
                    per_cycle=[move(1, occupied, product), form(1, enzyme)], publish_extent=True)


active, unmarked, occupied, marked = (
    cell.stock(cytosol, name, U) for name in (
        "active_rpusd2", "trna_ile_u34", "rpusd2_ile_u34", "trna_ile_psi34",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=active).named("rpusd2_access"),
    Access(pool=unmarked).named("ile_u34_access"),
    WobbleIsomerization(enzyme=active, substrate=unmarked, occupied=occupied, product=marked),
    *(ile.IleCharging(ligase=ile.active, free=ile.ile, empty=s, charged=ile.charged,
                      atp=ile.atp_c, released=ile.amp, phosphate=ile.ppi).named(label)
      for s, label in ((unmarked, "charge_ile_u34"), (marked, "charge_ile_psi34"))),
    synthesis(active, 0 * U / T, source="Conditional cytosolic enzyme input."),
    degradation(active, 0.05 / T, source="Borrow RPUSD1 unoccupied lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, unmarked, occupied, marked)}
