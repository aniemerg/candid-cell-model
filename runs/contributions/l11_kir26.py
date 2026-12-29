"""Conditional inward K flux from the small exported Kir2.6 fraction.

Compare Na/K pump substrate and coat occupancy after an ER tetramer
pulse versus direct surface delivery. Count one tetramer in every
transport state and include both sides of the potassium balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions import l11_copii as coat
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MuscleInwardFlux(Component):
    source = (
        "B7U540 PMID 20074522 inward rectification. PMC3059001 ER "
        "retention of Kir2.6. Assume preassembled homotetramers with "
        "tenfold lower effective COPII capture than ordinary cargo, "
        "2/T ER access and one slot per channel. Consider a short "
        "muscle pulse with voltage held below K reversal and permissive "
        "PIP2. Borrow CLIC5 0.05/(U T) for inward flux only. No voltage "
        "prediction or heteromeric assembly."
    )
    precursor: Stock = reads_amount(U)
    channels: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    conductance = parameter(0.05 / (U * T), nonnegative=True)
    access = share(precursor, capacity=limit * precursor, grant=proportional)
    enter = flow(source=outside, target=inside, rate=conductance * channels * outside, publish_total=True)


er, loaded, outbound, golgi, surface = (
    cell.stock(cytosol, "kir26_tetramer_" + name, U)
    for name in ("er", "copii", "outbound", "golgi", "surface")
)
parts: tuple[Component, ...] = (
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi, capture=0.09 / (U * T)).named("kir26_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("kir26_delivery"),
    MuscleInwardFlux(precursor=er, channels=surface, inside=potassium_in, outside=potassium_out),
    synthesis(er, 0 * U / T, source="Optional assembled muscle channel pulse."),
    degradation(er, 0.1 / T, source="Assume 10 T ER lifetime with stable exported fraction."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (er, loaded, outbound, golgi, surface)}
