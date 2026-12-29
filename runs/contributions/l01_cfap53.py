"""PMID 33347437. Mouse nodal TTC25 localization depends on basal
CFAP53. Restrict this comparison to a nodal cilium and retain the
direct ciliary ODAD4 input for airway cells. At fixed other docking
partners vary CFAP53 and compare equipped registers. Count TTC25
across waiting, held, ciliary ODAD4, docking set, equipped and used.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ahi1 import AhiDelivery
from runs.contributions.l12_dnaaf19 import odad4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Ttc25Entry(AhiDelivery):
    source = (
        "PMID 33347437 association and compartment dependence. Assume "
        "one reusable satellite CFAP53 site per TTC25, pooling entry "
        "and retention. Borrow basal AHI1 1 T unit-input capture and "
        "1 T release. No change to airway motor composition."
    )


site = cell.stock(cytosol, "satellite_cfap53", U)
waiting = cell.stock(cytosol, "preciliary_ttc25", U)
held = cell.stock(cytosol, "cfap53_ttc25", U)
parts: tuple[Component, ...] = (Ttc25Entry(site=site, remote=waiting, held=held, local=odad4),)
start: dict[Stock, Quantity] = {site: 0 * U, waiting: 0 * U, held: 0 * U}
