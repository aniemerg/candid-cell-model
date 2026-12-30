"""Optional maturation pulse at one mitochondrial small-subunit Fe-S site.

R03 CPX-6863 ComplexTab 942: one BOLA3, one GLRX5, one GSH and one
[2Fe-2S] per loaded carrier. Track intact paired capacity over a short
pulse. Assume GSH remains available throughout. Donor counts transferable
clusters on upstream scaffolds, without modeling free inorganic species.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l03_mettl17 import immature
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.contributions.l01_niaufx import small as donor


class ClusterDelivery(Component):
    source = (
        "PMID 30137089, 1:1 apo BOLA3/GLRX5 accepts and transfers clusters "
        "in vitro. PMC10681725 Fig 3E, human cell proteomics supports "
        "structural [2Fe-2S] delivery from this node. Track one mS25-related "
        "site, with other structural sites supplied. Assume productive "
        "insertion precedes METTL17 action, pooling possible intermediates. "
        "The METTL17 [4Fe-4S] cofactor is separate."
    )
    donor: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    recipient: Stock = reads_amount(U)
    # At unit inputs match the 1 T association scale in l03_mettl17.
    # Assume fourfold slower exchange back to abundant upstream acceptors.
    loading = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(0.25 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(loaded, capacity=ceiling * loaded, grant=proportional)
    bind = cycle(
        rate=loading * donor * empty,
        per_cycle=[spend(1, donor), spend(1, empty), form(1, loaded)],
    )
    unload = cycle(
        rate=exchange * loaded,
        per_cycle=[spend(1, loaded), form(1, donor), form(1, empty)],
    )
    deliver = cycle(
        rate=transfer * loaded * precursor,
        per_cycle=[spend(1, loaded), spend(1, precursor), form(1, empty), form(1, recipient)],
        publish_extent=True,
    )


empty = cell.stock(matrix, "bola3_glrx5_apo_capacity", U)
loaded = cell.stock(matrix, "cpx6863_loaded", U)
precursor = cell.stock(matrix, "mtssu_awaiting_ms25_cluster", U)
delivery = ClusterDelivery(
    donor=donor, empty=empty, loaded=loaded, precursor=precursor, recipient=immature,
)
parts: tuple[Component, ...] = (delivery,)
# A unit pulse of donor and precursor can reuse the quarter-unit carrier
# capacity. Donor + loaded + delivery extent counts the cluster input.
start: dict[Stock, Quantity] = {empty: 0.25 * U, loaded: 0 * U, precursor: 0 * U}

parts = (*parts, *shared_draws(empty))
