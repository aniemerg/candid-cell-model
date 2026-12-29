"""R-HSA-2168046. Which newly secreted XII remains at fibrils?

PMID 21593211 supports MMP12-dependent fragmentation of collagen
XII in human aortic matrix without resolving the splice form. Apply
to a selected small trimer cohort, leaving long-chain glycan display
intact. PMC2199960 supports association with fibrillar collagen I.
Represent one exposed patch per mature pyridinoline marker. The
chemical link is neither cut nor assumed to be the binding epitope.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l02_col12a1 import small
from runs.contributions.l02_hlpyr import mature
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TypeXIIResidence(Component):
    source = (
        "Assume 2 T secretion and type XIV-like capture at unit "
        "available patch, with 4 T residence absent cleavage. Use "
        "0.25/T at unit processed enzyme for loss of intact bound XII, "
        "matching dissociation. Group fragments per trimer and assume "
        "immediate release from fibrils. Buffer water and metals."
    )
    golgi: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    cleavage = parameter(0.25 / (U * T), nonnegative=True)
    limit = parameter(1 / T, nonnegative=True)
    access = share(held, capacity=limit * held, grant=proportional)
    secrete = flow(source=golgi, target=free, rate=transit * golgi)
    bind = cycle(rate=capture * free * patch,
                 per_cycle=[move(1, free, held), spend(1, patch)])
    leave = cycle(rate=off * held, per_cycle=[move(1, held, free), form(1, patch)])
    cut = cycle(rate=cleavage * enzyme * held,
                per_cycle=[move(1, held, product), form(1, patch)], publish_extent=True)


active = cell.stock(cytosol, "extracellular_active_mmp12", U)
free, held, product = states = tuple(
    cell.stock(cytosol, "matrix_col12a1_small_" + label, U)
    for label in ("secreted", "on_type_i", "fragment_set")
)
route = TypeXIIResidence(golgi=small[4], free=free, patch=mature, held=held,
                         enzyme=active, product=product)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Supply processed MMP12 only for selected matrix."),
    degradation(active, 0.05 / T, source="Match MMP1 extracellular lifetime."),
)
# At fixed small-chain input compare free patches and XII rebinding
# across MMP12 doses. Count held in pyridinoline totals and each
# matrix state as three small COL12A1 chain equivalents.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, *states)}
