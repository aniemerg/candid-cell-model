"""Neuronal pulse of SNAP25 with one remaining acyl acceptor.

Compare free terminal VAMP2 and palmitoyl-CoA at matched KIF1A cargo
with and without ZDHHC17. Include bound VAMP2 in terminal counts and
one newly transferred palmitate in each modified SNAP25 state. End at
complex assembly without assigning subsequent fusion or release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_kif1a import terminal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SnapMaturation(Component):
    source = (
        "Q8IUH5 RHEA:36683, PMID 15603740 HIP14 activity on SNAP25, "
        "PMC2655257 membrane association. Select a partially acylated "
        "cohort and assume one final transfer licenses delivery. Lump "
        "transit to a terminal into a 2 T delay. PMID 9759724 neuronal "
        "SNARE structure motivates one syntaxin-1 and one VAMP2 per "
        "SNAP25. Assume stable assembly over this pulse, with 1/T at "
        "unit partners for acyl transfer and capture as for SNAP23."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    syntaxin: Stock = reads_amount(U)
    vamp: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    acylate = cycle(rate=activity * enzyme * precursor * donor,
                    per_cycle=[move(1, precursor, modified), move(1, donor, released)],
                    publish_extent=True)
    deliver = flow(source=modified, target=available, rate=transit * modified)
    capture = cycle(rate=assembly * syntaxin * available * vamp,
                    per_cycle=[move(1, available, assembled), spend(1, syntaxin), spend(1, vamp)],
                    publish_extent=True)


active = cell.stock(cytosol, "golgi_active_zdhhc17", U)
precursor = cell.stock(cytosol, "golgi_partial_snap25", U)
modified = cell.stock(cytosol, "golgi_acylated_snap25", U)
available = cell.stock(cytosol, "terminal_snap25", U)
syntaxin = cell.stock(cytosol, "terminal_syntaxin1", U)
assembled = cell.stock(cytosol, "terminal_snap25_syntaxin1_vamp2", U)
route = SnapMaturation(enzyme=active, precursor=precursor, donor=acyl_c, released=coa,
                       modified=modified, available=available, syntaxin=syntaxin,
                       vamp=terminal, assembled=assembled)
supply = synthesis(active, 0 * U / T, source="Optional neuronal cohort.")
loss = degradation(active, 0.05 / T, source="Assume 20 T residence as for HHAT.")
parts: tuple[Component, ...] = (
    route, supply, loss,
    # Mature SNAP25 is finished into a bundle here, by the Munc18 template
    # of l11_stx1a and by the STX1B cohort of l11_stx1b; syntaxin-1 is spent
    # here, by that template and by the SNAP47 route of l11_snap47. One
    # policy each, owned with the stocks.
    Access(pool=available).named("terminal_snap25_access"),
    Access(pool=syntaxin).named("terminal_syntaxin1_access"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (active, precursor, modified, available, syntaxin, assembled)
}
