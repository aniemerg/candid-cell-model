"""Q99729. PMID 18480411, cultured oligodendrocyte MBP granules
and mouse brain. Transfer the requirement for CBF-A in peripheral
localization to an optional human oligodendrocyte cohort. Cytosolic
stocks distinguish cell body, transit and distal RNA without a spatial
grid. Assume A2 and motor capacity permissive, translation repressed
until delivery, one CBF-A per cargo and rapid protein return.
Compare granule retention, distal MBP and shared ribosome availability
at fixed RNA with varying CBF-A. RNA persists through delivery until
ordinary message decay. Count free plus transporting CBF-A.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MbpTransit(Component):
    source = "Assume unit-factor loading in 1 T and 2 T travel, half the modeled active message lifetime."
    body: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    granule: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transport = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=capture * body * factor,
                 per_cycle=[move(1, body, granule), spend(1, factor)])
    deliver = cycle(rate=transport * granule,
                    per_cycle=[move(1, granule, distal), form(1, factor)], publish_extent=True)


body, free, granule, distal, inactive, busy, product = (
    cell.stock(cytosol, name, U) for name in (
        "mbp_somatic_rna", "available_hnrnpab", "mbp_cbfa_granule", "mbp_distal_rna",
        "mbp_distal_inactive", "mbp_distal_ribosomes", "new_myelin_basic_protein",
    )
)
parts: tuple[Component, ...] = (
    MbpTransit(body=body, factor=free, granule=granule, distal=distal),
    tr.Translation(message=distal, free=tr.free, engaged=busy, product=product).named("mbp_local_translation"),
    tr.MessageDecay(message=distal, inactive=inactive).named("mbp_distal_decay"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (body, free, granule, distal, inactive, busy, product)}
