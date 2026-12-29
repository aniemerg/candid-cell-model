"""Insulin pulse in a GRB14-expressing cell. Compare GLUT4 release
at fixed uptake capacity with 0 or 1 U cytosolic GRB14. Count masked
complexes once each toward receptor, insulin, phosphate and adaptor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_insr import active, internal, pit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReceptorMask(Component):
    source = (
        "Q14449 PMID 16246733, BPS pseudosubstrate in the insulin receptor "
        "kinase groove. Assume one effective adaptor per activated receptor "
        "unit temporarily excludes substrates and LAR. Retain DAB2-dependent "
        "uptake at the l06_insr rate, releasing GRB14 upon entry. Borrow "
        "its unit association scale for capture and 1 T residence without "
        "uptake. Use LAR shared surface access and allow two unit exits."
    )
    free: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    masked: Stock = reads_amount(U)
    pits: Stock = reads_amount(U)
    endosomal: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    entry = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(masked, capacity=limit * masked, grant=proportional)
    inhibit = cycle(rate=binding * free * signal,
                    per_cycle=[move(1, signal, masked), spend(1, free)])
    restore = cycle(rate=off * masked,
                    per_cycle=[move(1, masked, signal), form(1, free)])
    uptake = cycle(rate=entry * pits * masked,
                   per_cycle=[move(1, masked, endosomal), form(1, free)], publish_extent=True)


grb14 = cell.stock(cytosol, "free_grb14", U)
masked = cell.stock(cytosol, "grb14_surface_phospho_insr", U)
parts: tuple[Component, ...] = (
    ReceptorMask(free=grb14, signal=active, masked=masked, pits=pit, endosomal=internal),
)
start: dict[Stock, Quantity] = {grb14: 0 * U, masked: 0 * U}
