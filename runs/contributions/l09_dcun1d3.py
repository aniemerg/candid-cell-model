"""Q8IWE4. PMID 19617556 supports membrane-localized DCNL3
and CUL3 neddylation. Use l06_pum2 translated product, assuming
permissive lipidation and delivery. PMID 23201271 motivates
UBE2M cofactor binding. Resolve an optional additional pulse of
membrane-accessible CUL3-RBX1 pairs outside committed KEAP1.
After both transfers allow exchange into the l09_spop competent
inventory. Compare charged donor availability and SPOP assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_pum2 import product
from runs.contributions.l09_dcun1d2 import DonorPositioning, AssistedNeddylation, free, loaded
from runs.contributions.l09_spop import core_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class DcnArrival(Component):
    source = (
        "Assume a 1 T maturation delay for synthesized cofactor "
        "at buffered acyl donor. Count one per occupied UBE2M."
    )
    nascent: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    localize = flow(source=nascent, target=local, rate=transit * nascent)


class MembraneNeddylation(AssistedNeddylation):
    source = (
        "Borrow DCUN1D2 transfer rates for matched comparison. "
        "One NEDD8 per arm. Half has one, newly generated paired "
        "cores have two. Count only this increment against UBE2M "
        "discharge. Pool membrane exit with the final transfer."
    )


local, bound, initial, half = states = tuple(cell.stock(cytosol, name, U) for name in (
    "membrane_dcun1d3", "dcun1d3_ac_ube2m_nedd8", "membrane_cul3_pair", "membrane_cul3_pair_nedd8",
))
parts: tuple[Component, ...] = (
    DcnArrival(nascent=product, local=local),
    DonorPositioning(inhibitor=local, partner=loaded, bound=bound).named("dcun1d3_donor"),
    MembraneNeddylation(positioned=bound, cofactor=local, idle=free,
                        initial=initial, half=half, active=core_c),
    Access(pool=local).named("local_dcun1d3_access"),
    Access(pool=bound).named("dcun1d3_donor_access"),
    degradation(local, 0.1 / T, source="Borrow 10 T free lifetime from DCUN1D2."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
