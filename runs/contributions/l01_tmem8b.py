"""Ezrin-associated NGX6a turnover through a shared proteasome slot.

A6NDV4. PMID 25378401 reports NGX6a association with ezrin and
proteasome-dependent loss without detectable ubiquitination in
cultured human cells. Model a membrane-adjacent NGX6a cohort, without
assigning EGFR regulation. Compare cortical ezrin tether and other
proteasome clients at matched NGX6a and varied marked ezrin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ezrin import marked
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EzrinPresentation(Component):
    source = (
        "Assume access to open ezrin before actin capture, using its "
        "1 U encounter and 2 T reversible residence scales. Lump "
        "extraction and presentation at the shared Capture rate. "
        "Assume ezrin release on commitment without changing its "
        "PIP2 or phosphate. No ubiquitin donor assigned."
    )
    cargo: Stock = reads_amount(U)
    ezrin: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    dock = cycle(rate=bind * cargo * ezrin,
                 per_cycle=[move(1, cargo, paired), spend(1, ezrin)])
    leave = cycle(rate=off * paired,
                  per_cycle=[move(1, paired, cargo), form(1, ezrin)])
    commit = cycle(rate=capture * paired * slot,
                   per_cycle=[move(1, paired, occupied), spend(1, slot), form(1, ezrin)])


cargo, paired, occupied, products = (cell.stock(cytosol, name, U) for name in
    ("ngx6a", "ezrin_ngx6a", "proteasome_ngx6a", "ngx6a_peptide_equivalents"))
parts: tuple[Component, ...] = (
    EzrinPresentation(cargo=cargo, ezrin=marked, paired=paired, slot=free, occupied=occupied),
    Access(pool=paired).named("ngx6a_presentation"),
    Process(bound=occupied, free=free, products=products).named("process_ngx6a"),
)
# Sum all four for NGX6a input. Occupied also holds one proteasome slot.
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, paired, occupied, products)}
