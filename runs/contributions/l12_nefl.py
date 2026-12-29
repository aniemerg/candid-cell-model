"""R-HSA-9610879 and PMID 15686490. Neurofilament light binds
GluN1 and increases surface expression with GluN2B in HEK cells.
Interpret the existing NR2B cargo as assembled with GluN1. Assume
one accessible NEFL contact and independent PSD-95 occupancy of
GluN2B. Compare uptake at matched KIF17 delivery with varying NEFL.
Both new forms contain one assembled receptor and one NEFL site,
and the dual form also contains one DLG4.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_dlg4 import surface, retained, dlg4
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ReceptorAnchor(Component):
    source = (
        "Borrow DLG4 association 1/(U T) and release 0.25/T for "
        "both contacts. Model stabilization as protection from "
        "uptake while occupied. Do not infer a ubiquitination rate."
    )
    receptor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=on * receptor * site,
                 per_cycle=[move(1, receptor, held), spend(1, site)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, receptor), form(1, site)])


site, anchored, dual = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("postsynaptic_nefl_sites", "nefl_nr1_nr2b", "nefl_nr1_nr2b_dlg4")
)
parts: tuple[Component, ...] = (
    ReceptorAnchor(receptor=surface, site=site, held=anchored).named("nefl_free_receptor"),
    ReceptorAnchor(receptor=retained, site=site, held=dual).named("nefl_dlg4_receptor"),
    ReceptorAnchor(receptor=anchored, site=dlg4, held=dual).named("dlg4_nefl_receptor"),
    Access(pool=site).named("nefl_site_access"),
    Access(pool=anchored).named("nefl_nr1_access"),
    Access(pool=dual).named("nefl_nr1_dlg4_access"),
    synthesis(site, 0 * U / T, source="Optional local NEFL supply. Liver totals do not set synaptic sites."),
    degradation(site, 0.05 / T, source="Assume 20 T mean unoccupied site lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
