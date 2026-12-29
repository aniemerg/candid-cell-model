"""Q96QB1. At matched membrane RhoA and beta1 supply vary
TNS4 and compare DIAPH1 access to RhoA-GTP. Occupied complex
retains one integrin tail, one tensin and one DLC1. Each local
reset retains all three and releases one orthophosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_tns4 import capped
from runs.contributions.l02_arhgap18 import signal, membrane, phosphate_c
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TensinDock(TransContact):
    source = (
        "PMID 17190795 phosphotyrosine-independent CTEN SH2 "
        "interaction and DLC1 localization. Assume concurrent beta1 "
        "contact, with GAP departure before tail release. Borrow "
        "TNS4 1/(U T) encounter and 2 T residence."
    )


class LocalHydrolysis(Component):
    source = (
        "UniProt Q96QB1 RhoA GAP. Treat recruitment as enabling "
        "access to this membrane cohort without changing intrinsic "
        "activity. Borrow ARHGAP18 1/(U T) dilute coefficient, "
        "water buffered. Other GTPases excluded."
    )
    local: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=activity * local * loaded,
                      per_cycle=[move(1, loaded, resting), form(1, pi)], publish_extent=True)


free = cell.stock(cytosol, "available_dlc1", U)
held = cell.stock(cytosol, "beta1_tns4_dlc1", U)
parts: tuple[Component, ...] = (
    TensinDock(receptor=capped, sites=free, occupied=held),
    LocalHydrolysis(local=held, loaded=signal, resting=membrane, pi=phosphate_c),
    Access(pool=capped).named("beta1_tns4_access"),
    Access(pool=free).named("available_dlc1_access"),
    synthesis(free, 0 * U / T, source="Optional focal adhesion DLC1 supply."),
    degradation(free, 0.1 / T, source="Borrow free ARHGAP18 lifetime 10 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
