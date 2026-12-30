"""Matrix ribonucleotide salvage via NME6:RCC1L, O75414 RHEA:18113.

PMIDs 37439264 and 37770567 support RCC1L-dependent activity. Count
matrix-competent NME6 sites in associated complexes only, independent
of the optional IMS-facing l11_rcc1l population. Choose CDP to supply
POLRMT and TRNT1. PMID 17999954 supports CMP as a weak human CMPK2
substrate. CMP from REXO2 or cardiolipin synthesis can alternatively
exit through SLC25A36. Recovery conserves CMP + CDP + CTP in isolation
and costs two ATP per completed CTP in the forward regime.
At high ADP, NME6 return can feed CMPK2 to recover two ATP
per net CTP converted to exportable CMP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l03_slc25a36 import cmp_m, ctp_m
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytidineRecovery(Component):
    source = (
        "Assume buffered Mg and dilute substrates. Use the matrix "
        "pyrimidine exchange scale of 1/T at unit ATP and NME6. "
        "Assign weaker CMP capture a tenfold lower effective rate "
        "as an assumption. Cap competing CMP and CDP exits at 2/T. "
        "MAR04026 reverse CMPK2 borrows the forward coefficient. "
        "Assume unit equilibrium ratio, matching the separate NME6 return."
    )
    kinase: Stock = reads_amount(U)
    ndk: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    cdp: Stock = reads_amount(U)
    ctp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    first = parameter(0.1 / (U * U * T), nonnegative=True)
    second = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(cmp, capacity=limit * cmp, grant=proportional)
    cdp_access = share(cdp, capacity=limit * cdp, grant=proportional)
    backward = parameter(0.1 / (U * U * T), nonnegative=True)
    return_cmp = cycle(
        rate=backward * kinase * cdp * adp,
        per_cycle=[move(1, cdp, cmp), move(1, adp, atp)], publish_extent=True,
    )
    intermediate = cycle(
        rate=first * kinase * cmp * atp,
        per_cycle=[move(1, cmp, cdp), move(1, atp, adp)], publish_extent=True,
    )
    recover = cycle(
        rate=second * ndk * cdp * atp,
        per_cycle=[move(1, cdp, ctp), move(1, atp, adp)], publish_extent=True,
    )


kinase = cell.stock(matrix, "active_cmpk2", U)
active = cell.stock(matrix, "active_nme6_rcc1l", U)
cdp = cell.stock(matrix, "cdp", U)
route = CytidineRecovery(kinase=kinase, ndk=active, cmp=cmp_m, cdp=cdp,
                         ctp=ctp_m, atp=atp_m, adp=adp_m)
parts: tuple[Component, ...] = (
    route,
    *(part for e in (kinase, active) for part in (
        synthesis(e, 0.05 * U / T, source="Balance unit imported, assembled catalytic stock."),
        degradation(e, 0.05 / T, source="Borrow AK3 illustrative lifetime of 20 T."),
    )),
)
start: dict[Stock, Quantity] = {kinase: 1 * U, active: 1 * U, cdp: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l03_nme6_active_access"),
)
