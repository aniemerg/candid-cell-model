"""Optional junctional capture of the existing KRIT1 cohort in endothelium.

CPX-984, ComplexTab 314, ECO:0000353: Q9BSQ5(1), Q9BUL8(2), O00522(0).
Count a preformed CCM2 plus two PDCD10 subunit scaffold. The KRIT1
multiplicity is unresolved. Use one accessible KRIT1 per scaffold.
Conserve structural proteins during this short redistribution interval.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_krit1 import krit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JunctionalCapture(Component):
    source = (
        "Stockton et al. PMID 20308363: KRIT1 and CCM2 interaction supports "
        "endothelial junctional localization. Combine association and arrival "
        "at a junction in one step, with return on release. Assume only free "
        "cytosolic KRIT1 exchanges on this timescale. This spatial restriction "
        "does not assert overlap of CCM2 and ICAP1 binding sites. Junctional "
        "occupancy alone does not specify permeability."
    )
    mobile: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(mobile, capacity=ceiling * mobile, grant=proportional)
    # PMC4317034 Table 4: isolated CCM2 PTB with KRIT1 motif 3 peptide,
    # Kd 15.5 ± 4.0 μM. Assume the same scale as the ICAP1 comparison
    # in l12_krit1 (5 μM corresponds to 1 U) and equal synthetic on-rates.
    # Cross-assay scaling to a complete complex is an illustrative estimate.
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter((15.5 / 5) / T, nonnegative=True)
    recruit = cycle(
        rate=capture * mobile * scaffold,
        per_cycle=[spend(1, mobile), spend(1, scaffold), form(1, junction)],
    )
    return_to_pool = cycle(
        rate=release * junction,
        per_cycle=[spend(1, junction), form(1, mobile), form(1, scaffold)],
    )


scaffold = cell.stock(cytosol, "ccm2_pdcd10_scaffold", U)
junction = cell.stock(cytosol, "junctional_cpx984", U)
capture = JunctionalCapture(mobile=krit, scaffold=scaffold, junction=junction)
# The scaffold also joins HEG1-anchored KRIT1 in l05_heg1. One policy, owned here.
parts: tuple[Component, ...] = (capture, Access(pool=scaffold).named("l12_ccm2_pdcd10_scaffold_access"))
# Supply this optional scaffold alongside the KRIT1 cohort for the endothelial case.
# Without an added cohort the pre-existing ICAP1 comparison is unchanged.
start: dict[Stock, Quantity] = {scaffold: 0 * U, junction: 0 * U}
