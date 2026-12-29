"""Partition newly made cholesteryl oleate before droplet hydrolysis.

At fixed SOAT1 and CES1 compare sterol return with and without a
droplet LDAH pulse. Include both ester locations in sterol and oleoyl
balances. Only hydrolysis releases free oleate, without CoA activation.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l01_lipe import oleate
from runs.contributions.l01_soat1 import ester
from runs.contributions.l02_ces1 import SterolEsterRelease
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l11_rab18 import active as rab18
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SterolStorage(Component):
    source = (
        "Assume neutral ester access at the ER-droplet contacts used "
        "by TAG, borrowing Rab18 0.2/T filling per unit active contact "
        "and 2/T access with ER CES1. Only the growing-droplet interval."
    )
    contact: Stock = reads_amount(U)
    source_pool: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    delivery = parameter(0.2 / (U * T), nonnegative=True)
    access = share(source_pool, capacity=limit * source_pool, grant=proportional)
    load = flow(source=source_pool, target=stored, rate=delivery * contact * source_pool, publish_total=True)


class DropletEsterRelease(SterolEsterRelease):
    source = (
        "Q9H6V9 RHEA:36403 PMID 24357060 weak in vitro CE hydrolysis "
        "and doi:10.1038/s41467-024-50949-y macrophage sterol mobilization. "
        "PMC5234725 found normal mouse CE turnover without LDAH. Model "
        "a conditional low activity at one tenth CES1 scale, with rapid "
        "sterol return to ER and buffered water and protons."
    )


active = cell.stock(cytosol, "droplet_active_ldah", U)
stored = cell.stock(cytosol, "droplet_cholesteryl_oleate", U)
parts: tuple[Component, ...] = (
    SterolStorage(contact=rab18, source_pool=ester, stored=stored).named("ldah_sterolstorage"),
    DropletEsterRelease(active=active, substrate=stored, sterol=cholesterol, fatty=oleate,
                        activity=0.05 / (U * T)),
    synthesis(active, 0 * U / T, source="Optional droplet enzyme pulse."),
    degradation(active, 0.05 / T, source="Borrow CES1 20 T mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, stored: 0 * U}
