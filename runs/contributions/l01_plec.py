"""Conditional vimentin-rich G2/M comparison. At matched LINC nodes
vary assembled cytosolic cyclin B1-CDK1 and follow new IF anchoring.
Each mobile unit contains one plectin and one IF binding equivalent.
Include actin-associated and anchored units in both balances. Released
IF denotes a vacant site, not a newly polymerized vimentin molecule.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_linc import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MitoticPlectin(Component):
    source = (
        "PMID 8626512, purified CDK1 phosphorylation of repeat 6, and "
        "PMID 8688558, mitotic redistribution from vimentin in CHO cells. "
        "Assume one effective phosphate sufficient to release the mobile "
        "fraction. Borrow IRP2 unit transfer hazard. Anchored plectin must "
        "first dissociate. Follow only a brief pulse before phosphate "
        "removal. Keratin-specific behavior remains unresolved."
    )
    kinase: Stock = reads_amount(U)
    associated: Stock = reads_amount(U)
    diffuse: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    separate = cycle(rate=activity * kinase * associated * atp,
                     per_cycle=[move(1, associated, diffuse), form(1, vacant), move(1, atp, adp)],
                     publish_extent=True)


diffuse = cell.stock(cytosol, "mitotic_diffuse_phospho_plectin", U)
vacant = cell.stock(cytosol, "released_plectin_if_sites", U)
parts: tuple[Component, ...] = (
    MitoticPlectin(kinase=pair, associated=mobile, diffuse=diffuse, vacant=vacant,
                   atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {diffuse: 0 * U, vacant: 0 * U}
