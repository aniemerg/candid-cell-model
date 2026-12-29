"""Q8ND56 and Q9NRA8, PMID 26027925, 29510985 and 32354837.
Resolve LSM14A-dependent P-body localization of mobile 4E-T.
Restrict to available carrier before eIF4E capture. At fixed total
4E-T compare nuclear import across LSM14A site inputs. Count held
in both transporter and site inventories. No decay implied by entry.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_eif4enif1 import carrier
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PBodyRetention(Component):
    source = (
        "Assume pre-existing P-body sites with DDX6 and RNA permissive. "
        "One LSM14A allotment per carrier, closed during transport pulse. "
        "Assume 1 T entry at unit sites and 2 T residence."
    )
    site: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    retain = cycle(rate=binding * site * free,
                   per_cycle=[move(1, free, held), spend(1, site)], publish_extent=True)
    return_carrier = cycle(rate=off * held, per_cycle=[move(1, held, free), form(1, site)])


site = cell.stock(cytosol, "p_body_lsm14a_sites", U)
held = cell.stock(cytosol, "p_body_lsm14a_eif4enif1", U)
parts: tuple[Component, ...] = (
    Access(pool=carrier).named("mobile_4et_access"),
    PBodyRetention(site=site, free=carrier, held=held),
)
start: dict[Stock, Quantity] = {site: 0 * U, held: 0 * U}
