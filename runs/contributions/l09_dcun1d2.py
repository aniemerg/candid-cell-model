"""Q6PH85, PMIDs 23201271 and 26906416. Select cytosolic
DCUN1D2 recognition of acetylated NEDD8-UBE2M and CUL3-RBX1.
Count an assisted donor once in E2, cofactor and NEDD8 balances.
Compare active KEAP1 and nuclear SCF activation as they compete
for loaded UBE2M. Basal transfer stays on unbound E2 only.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_ube2m import loaded, free, nascent, single, ligase
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class DonorPositioning(InhibitorBinding):
    source = (
        "Select E2-first encounters. Assume one cofactor per charged "
        "UBE2M, 1 T association at unit partner and 2 T residence."
    )


class AssistedNeddylation(Component):
    source = (
        "Borrow the fourfold assisted to basal ratio from l09_dcun1d5 "
        "for this paralog comparison. Two available CUL3 arms before "
        "the first transfer and one thereafter. Release both partners "
        "after each transfer. Keep the two-mark activation requirement."
    )
    positioned: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    initial: Stock = reads_amount(U)
    half: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    transfer = parameter(4 / (U * T), nonnegative=True)
    first = cycle(rate=2 * transfer * positioned * initial,
                  per_cycle=[spend(1, positioned), form(1, cofactor), form(1, idle),
                             move(1, initial, half)])
    second = cycle(rate=transfer * positioned * half,
                   per_cycle=[spend(1, positioned), form(1, cofactor), form(1, idle),
                              move(1, half, active)], publish_extent=True)


factor = cell.stock(cytosol, "available_dcun1d2", U)
bound = cell.stock(cytosol, "dcun1d2_ac_ube2m_nedd8", U)
parts: tuple[Component, ...] = (
    DonorPositioning(inhibitor=factor, partner=loaded, bound=bound),
    AssistedNeddylation(positioned=bound, cofactor=factor, idle=free,
                        initial=nascent, half=single, active=ligase),
    *(Access(pool=s).named("dcun1d2_" + label + "_access") for s, label in (
        (factor, "free"), (bound, "bound"), (nascent, "initial"), (single, "half"),
    )),
    synthesis(factor, 0 * U / T, source="Optional cytosolic DCUN1D2 cohort."),
    degradation(factor, 0.1 / T, source="Borrow 10 T idle DCUN1D5 lifetime."),
)
start: dict[Stock, Quantity] = {factor: 0 * U, bound: 0 * U}
