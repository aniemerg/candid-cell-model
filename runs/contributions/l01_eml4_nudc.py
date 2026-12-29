"""EML4-dependent NUDC localization on the mitotic spindle.

PMID 25789526 reports EML4 association with NUDC, spindle recruitment
and kinetochore attachment phenotypes in human cells. Test an additive
attachment route at occupied lattice sites. Assume local permissive
action rather than direct NUDC binding to KMN. Hepatocyte totals and
turnover do not resolve the mitotic trimer fraction.

Compare dynactin return and remaining free KMN at matched EML4 with
different NUDC supply. Each local complex holds one NUDC opportunity,
three EML4 chains and one polymer footprint. Count the existing KNL1
module in both KMN states with one dynactin only before engagement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, form, parameter, reads_amount
from runs.contributions.l01_knl import kmn, attached, dynactin
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l12_eml4 import bound
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpindleContact(TransContact):
    source = (
        "Borrow EML4 1/(U T) association and 2 T residence. "
        "Require NUDC release before EML4 stripping."
    )


class LocalEngagement(Component):
    source = (
        "Assume low occupancy of a reusable NUDC-positive lattice "
        "patch. Match ordinary KMN engagement at unit local input."
    )
    local: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    contact = parameter(1 / (U * T), nonnegative=True)
    attach = cycle(rate=contact * local * waiting,
                   per_cycle=[move(1, waiting, engaged), form(1, scaffold)], publish_extent=True)


free = cell.stock(cytosol, "spindle_available_nudc", U)
local = cell.stock(cytosol, "lattice_eml4_nudc", U)
parts: tuple[Component, ...] = (
    SpindleContact(receptor=bound, sites=free, occupied=local).named("eml4_nudc_contact"),
    LocalEngagement(local=local, waiting=kmn, engaged=attached, scaffold=dynactin)
    .named("eml4_nudc_engagement"),
)
start: dict[Stock, Quantity] = {free: 0 * U, local: 0 * U}
