"""Competition for cytosolic ribosomes during multipass protein synthesis.

Follow cytosol-facing ribosomes and docking capacity at the ER boundary.
Completed chains leave this model via two cumulative extents in U. Assisted
delivery counts insertion attempts, with final topology and stability unknown.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Multipass(Component):
    source = (
        "R03 CPX-8021 Description (ECO:0005547, NOMO1 variant). "
        "DOI 10.1038/s41586-022-05330-8 Fig. 3, staged insertion intermediates "
        "including YIPF1 and TRAM2. Model recruitment to a ribosome-Sec61 "
        "intermediate after initial targeting. Pool BOS, PAT and GEL as one "
        "available set, without inferring subunit ratios from (0) markers. "
        "Fixed set total assumes negligible synthesis and loss over 4 T."
    )
    message: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    targeted: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)

    # Borrow the SC03 Translation defaults in arbitrary units. Assume stable
    # templates, rapid targeting, sufficient Sec61, amino acids and energy.
    loading = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    initiate = flow(source=free, target=targeted, rate=loading * free * message,
                    publish_total=True)
    # At 1 U of sites, recruitment competes equally with completion. Neither
    # this scale nor the proportional ceiling is experimentally calibrated.
    recruitment = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    exits = share(targeted, capacity=ceiling * targeted, grant=proportional)
    recruit = cycle(
        rate=recruitment * targeted * available,
        per_cycle=[spend(1, targeted), spend(1, available), form(1, docked)],
    )
    # Same termination rate on each route. No inferred acceleration by BOS.
    unassisted = flow(source=targeted, target=free, rate=turnover * targeted,
                      publish_total=True)
    assisted = cycle(
        rate=turnover * docked,
        per_cycle=[spend(1, docked), form(1, available), form(1, free)],
        publish_extent=True,
    )


message = cell.stock(cytosol, "multipass_mrna", U)
targeted = cell.stock(cytosol, "sec61_multipass_ribosomes", U)
available = cell.stock(cytosol, "available_bos_docking_sets", U)
docked = cell.stock(cytosol, "bos_multipass_ribosomes", U)
routing = Multipass(message=message, free=tr.free, targeted=targeted,
                    available=available, docked=docked)
parts: tuple[Component, ...] = (routing,)
# Synthetic docking capacity. The optional message cohort starts absent.
start: dict[Stock, Quantity] = {
    message: 0 * U, targeted: 0 * U, available: 1 * U, docked: 0 * U,
}
