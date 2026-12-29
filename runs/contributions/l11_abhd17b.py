"""Release NR2B from the postsynaptic scaffold during lipid turnover.

Count both new DLG4 forms toward the scaffold balance. With a distal
delivery pulse compare exposed surface and endosomal NR2B. Assume the
retained scaffold and its immediate precursor bear two acyl chains.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l08_dlg4 import retained, surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ScaffoldRelease(Component):
    source = (
        "Q5VST6 RHEA:19233, PMID 26701913 and PMID 27307232 rodent "
        "hippocampal neurons, PSD-95 depalmitoylation and declustering. "
        "Assume loss of the first of two lipid anchors suffices to lose "
        "local NR2B protection, with rapid receptor dissociation. Per-site "
        "hazard at unit enzyme matches l08_dlg4 spontaneous release, "
        "equal independent sites. Water buffered. Stop before reacylation."
    )
    enzyme: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(anchored, capacity=limit * anchored, grant=proportional)
    detach = cycle(rate=2 * activity * enzyme * anchored,
                   per_cycle=[move(1, anchored, mono), form(1, exposed), form(1, lipid)], publish_extent=True)
    finish = cycle(rate=activity * enzyme * mono, per_cycle=[move(1, mono, free), form(1, lipid)])


enzyme, mono, free = (
    cell.stock(cytosol, name, U) for name in
    ("postsynaptic_active_abhd17b", "dispersed_monoacyl_dlg4", "dispersed_depalmitoylated_dlg4")
)
parts: tuple[Component, ...] = (
    ScaffoldRelease(enzyme=enzyme, anchored=retained, exposed=surface, mono=mono, free=free, lipid=palmitate),
    synthesis(enzyme, 0 * U / T, source="Optional postsynaptic pulse."),
    degradation(enzyme, 0.1 / T, source="Borrow 10 T membrane lifetime from ABHD17A."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, mono: 0 * U, free: 0 * U}
