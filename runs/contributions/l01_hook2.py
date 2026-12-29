"""eLife 74538, FHIP2A-HOOK2 and Rab1A-positive tubules.
PMID 41493270 supports membrane-dependent Rab1 association.
Compare BICD2 and HOOK1/3 arrival at matched motor supply with
increasing HOOK2-specific adaptor. Count one Rab1A-positive carrier
in each waiting, loaded and delivered state. This membrane cohort
stays distinct from the resident Golgi Rab1B nucleotide cycle.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l11_fhf import HookLoading, HookDelivery, dynein, dynactin, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HookTwoLoading(HookLoading):
    source = (
        "Assume one intact FTS-HOOK2-FHIP2A equivalent recruits one "
        "dynein and dynactin to a membrane carrier. Borrow FHIP1A "
        "1 T unit-input recruitment and 2/T adaptor access ceiling."
    )


class HookTwoArrival(HookDelivery):
    source = (
        "Assume centripetal travel to the Golgi vicinity. Borrow FHIP1A "
        "1 T at unit ATP and one ATP equivalent with phosphate buffered. "
        "Return adaptor and motor together. No membrane fusion inferred."
    )


adaptor, cargo, loaded, arrived = (
    cell.stock(cytosol, name, U) for name in (
        "fts_hook2_fhip2a", "peripheral_rab1a_tubule", "hook2_motor_rab1a_tubule", "perinuclear_rab1a_tubule",
    )
)
parts: tuple[Component, ...] = (
    HookTwoLoading(cargo=cargo, adaptor=adaptor, motor=dynein, scaffold=dynactin, occupied=loaded),
    HookTwoArrival(occupied=loaded, adaptor=adaptor, motor=dynein, scaffold=dynactin,
                   arrived=arrived, atp=atp_c, adp=adp_c),
    synthesis(adaptor, 0 * U / T, source="Optional assembled HOOK2 adaptor supply."),
    degradation(adaptor, 0.05 / T, source="Borrow 20 T lifetime for unbound FHF."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, cargo, loaded, arrived)}
