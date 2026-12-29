"""O43312, PMID 12570871. Recombinant mouse MIM in vitro
(PMID 12482861) binds ATP-G-actin with Kd 0.06 micromolar versus
0.3 micromolar for ADP-G-actin. Bound actin can extend barbed ends
despite reduced nucleation. Transfer this distinction to ACTB with
the free pool assumed ATP-loaded. No nucleotide exchange while held.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_capg import vacant
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class MimExtension(Component):
    source = (
        "One WH2 site per subunit. Borrow MTSS2 association 2/(U T) "
        "and release 0.2/T since micromolar to U mapping is unknown. "
        "Assume delivery at the free-monomer rate in l12_capg, with "
        "the same requirement for existing polymer and open ends."
    )
    site: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    off = parameter(0.2 / T, nonnegative=True)
    growth = parameter(0.6 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * monomer * site,
                 per_cycle=[move(1, monomer, held), spend(1, site)])
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, monomer), form(1, site)])
    extend = cycle(rate=growth * ends * polymer * held,
                   per_cycle=[move(1, held, polymer), form(1, site)], publish_extent=True)


free = cell.stock(cytosol, "available_mtss1", U)
held = cell.stock(cytosol, "mtss1_actb", U)
parts: tuple[Component, ...] = (
    MimExtension(site=free, monomer=actb_protein, held=held, ends=vacant, polymer=filament),
    Access(pool=held).named("mtss1_actb_access"),
)
# Compare extension and Arp2/3-dependent growth across CAPG inputs.
# Held counts once each toward MTSS1 and ACTB until either exit.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
