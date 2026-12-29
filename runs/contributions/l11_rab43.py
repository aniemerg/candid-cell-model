"""Rab43 hydrolysis limits the window for nascent ADRB2 export.

Compare COPII demand and Gs exchange with fixed folded receptor and
different USP6NL activity. Count one nucleotide on each Rab43, one
released phosphate on reset, and receptor through all secretory stages.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l12_adrb2 import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GPCRSorting(Component):
    source = (
        "R-HSA-8847534 USP6NL-dependent Rab43 hydrolysis. PMID 29069590 "
        "mammalian beta2-AR surface expression supports a Rab43-sensitive "
        "ER export step. Assume transient sorting to a COPII-competent "
        "pool with rapid Rab release. No direct ADRB2 binding required. "
        "Fixed Rab pulse, buffered exchange machinery and water. Borrow "
        "1/T Rab27B exchange scale at unit GTP and same unit hazard for "
        "GAP and sorting. Include 0.1/T intrinsic reset."
    )
    # R-HSA-8847537 participants specify USP6NL despite the event title.
    # Assume rapid ER-Golgi Rab exchange, 2 T complex escape and 2/T
    # allocation. Count occupied with USP6NL and GTP-bound Rab43.
    occupied: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(0.1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    available = share(gap, capacity=limit * gap, grant=proportional)
    choice = share(occupied, capacity=limit * occupied, grant=proportional)
    rab_access = share(on, capacity=limit * on, grant=proportional)
    sorting = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=exchange * off * donor, per_cycle=[move(1, off, on), move(1, donor, released)])
    spontaneous = cycle(rate=basal * on, per_cycle=[move(1, on, off), form(1, pi)])
    recruit = cycle(rate=binding * on * gap, per_cycle=[move(1, on, occupied), spend(1, gap)])
    escape = cycle(rate=release * occupied, per_cycle=[move(1, occupied, on), form(1, gap)])
    reset = cycle(rate=activity * occupied,
                  per_cycle=[move(1, occupied, off), form(1, gap), form(1, pi)], publish_extent=True)
    select = flow(source=folded, target=ready, rate=sorting * on * folded, publish_total=True)


occupied = cell.stock(cytosol, "tgn_rab43_gtp_usp6nl", U)
gap, inactive, active, folded, ready, loaded, outbound, golgi = (
    cell.stock(cytosol, name, U) for name in (
        "membrane_active_usp6nl", "rab43_gdp", "secretory_rab43_gtp", "folded_er_adrb2",
        "export_ready_adrb2", "copii_loaded_adrb2", "golgi_bound_adrb2", "golgi_adrb2",
    )
)
parts: tuple[Component, ...] = (
    GPCRSorting(gap=gap, occupied=occupied, off=inactive, on=active, donor=gtp, released=gdp, pi=phosphate_c,
                folded=folded, ready=ready),
    Budding(cargo=ready, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("adrb2_export"),
    SurfaceDelivery(arrived=golgi, exposed=surface).named("adrb2_delivery"),
    synthesis(gap, 0 * U / T, source="Optional USP6NL membrane pulse."),
    degradation(gap, 0.1 / T, source="Borrow Rab regulator mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (occupied, gap, inactive, active, folded, ready, loaded, outbound, golgi)}
