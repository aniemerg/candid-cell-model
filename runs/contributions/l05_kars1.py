"""R-HSA-6786571 is resolved in l04_cdkal1. NCBI Gene 3735 and
PMID 10952987 support distinct cytosolic KARS1 and mitochondrial
forms. Assume both free t6A and ms2t6A tRNAs are chargeable with
equal activity, borrowing the matrix 0.1 U/T at unit inputs. This
resolves modification state without inferring an affinity difference.
Limit competing draws to 2/T of each pool like the KEOPS donor.
Count one round before decoding. Lysine comes from SLC25A29.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l03_aass import LysCharging
from runs.contributions.l03_slc25a29 import lys_c
from runs.contributions.l04_cdkal1 import t6a, modified
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CytosolicCharging(LysCharging):
    source = __doc__


class LysAccess(Component):
    source = __doc__
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


active = cell.stock(cytosol, "active_kars1", U)
early = cell.stock(cytosol, "charged_lys_t6a", U)
late = cell.stock(cytosol, "charged_lys_ms2t6a", U)
parts: tuple[Component, ...] = (
    LysAccess(pool=lys_c).named("lys_c_access"),
    LysAccess(pool=t6a).named("lys_t6a_access"),
    *(CytosolicCharging(enzyme=active, lys=lys_c, free=free, charged=product,
                        atp=atp_c, amp_out=amp, ppi_out=ppi).named(name)
      for free, product, name in ((t6a, early, "charge_t6a"), (modified, late, "charge_ms2t6a"))),
    synthesis(active, 0.05 * U / T, source="Assume supply balancing loss at 1 U."),
    degradation(active, 0.05 / T, source="Borrow 20 T lifetime from matrix KARS1."),
)
start: dict[Stock, Quantity] = {active: 1 * U, early: 0 * U, late: 0 * U}
