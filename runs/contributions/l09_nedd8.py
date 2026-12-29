"""Q15843. PMID 17132228 supports sequential activation of VHL
ligase. Transfer substrate-enhanced DCNL1 recruitment from HIF1A
(PMID 23401859) to the existing hydroxylated HIF2A cohort. Use
only client-bound activation here. The separate preactivated
input in l09_vhl remains available for comparison. At fixed loaded
UBE2M follow both HIF2A commitment and CUL1 activation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_vhl import occupied, committed, nuclear_donor, core
from runs.contributions.l09_ube2m import loaded, free
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SubstrateNeddylation(Component):
    source = (
        "Lump CUL2-RBX1 docking and DCNL1 recruitment. Assume one "
        "unit of each, 1 T at unit inputs and 2 T abortive residence. "
        "Borrow DCUN1D5 rapid E2 exchange and 1 T transfer at unit "
        "loaded UBE2M. Keep K699-linked NEDD8 on core after donor "
        "transfer. Use VHL package rate with core already bound."
    )
    client: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    dcn: Stock = reads_amount(U)
    poised: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    tagging = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=binding * client * precursor * dcn,
                    per_cycle=[move(1, client, poised), spend(1, precursor), spend(1, dcn)])
    detach = cycle(rate=release * poised,
                   per_cycle=[move(1, poised, client), form(1, precursor), form(1, dcn)])
    activate = cycle(rate=transfer * poised * charged,
                     per_cycle=[move(1, poised, assembled), move(1, charged, idle), form(1, dcn)],
                     publish_extent=True)
    tag = cycle(rate=tagging * assembled * donor,
                per_cycle=[move(1, assembled, product), spend(1, donor), form(1, recycled)])


precursor = cell.stock(nucleus, "unneddylated_cul2_rbx1", U)
dcn = cell.stock(nucleus, "free_dcun1d1", U)
poised = cell.stock(nucleus, "dcnl1_cul2_vhl_bc_hif2a", U)
assembled = cell.stock(nucleus, "nedd8_cul2_vhl_bc_hif2a", U)
# Both complexes count in VHL, ELOB/C, HIF2A and CUL2 totals.
# Add assembled and released core including retirement to NEDD8.
parts: tuple[Component, ...] = (
    SubstrateNeddylation(client=occupied, precursor=precursor, dcn=dcn, poised=poised,
                          charged=loaded, idle=free, assembled=assembled, donor=nuclear_donor,
                          product=committed, recycled=core),
    Access(pool=poised).named("dcnl1_vhl_access"),
    Access(pool=dcn).named("free_dcnl1_access"),
    synthesis(dcn, 0 * U / T, source="Conditional DCNL1 pulse."),
    degradation(dcn, 0.1 / T, source="Borrow DCUN1D5 free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, dcn, poised, assembled)}
