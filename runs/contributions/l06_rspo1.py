"""OPR-Q2MKA7-O75581. Couple DPY19L3-dependent RSPO1 secretion to
LRP6 availability. PMID 24349440 and 22575959 support extracellular
RSPO1 binding and R-spondin-dependent LGR4:ZNRF3 withdrawal. Count
one of each in a captured or internalized complex. Vary LGR4 at
fixed RSPO1 delivery, ZNRF3 and WNT8A. Compare LRP6 removal and
WNT8A priming. No direct RSPO1 phosphorylation or Wnt-independent
activation of LRP6.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_znrf3 import active, donor
from runs.contributions.l11_dpy19l3 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RspoOneClearance(Component):
    source = (
        "Assume concerted 1:1:1 recruitment. Borrow RSPO2-LGR6 unit "
        "encounter, 2 T escape time and R-HSA-4641205/4641246 one "
        "charged ubiquitin package before 1 T uptake. No recycling "
        "over the pulse. LRP6 turnover remains in l09_znrf3."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    tag = parameter(1 / (U * T), nonnegative=True)
    uptake = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=association * ligand * receptor * ligase,
                    per_cycle=[move(1, ligase, captured), spend(1, ligand), spend(1, receptor)])
    release = cycle(rate=off * captured,
                    per_cycle=[move(1, captured, ligase), form(1, ligand), form(1, receptor)])
    label = cycle(rate=tag * donor * captured, per_cycle=[move(1, captured, marked), spend(1, donor)])
    remove = flow(source=marked, target=internal, rate=uptake * marked, publish_total=True)


lgr4, captured, marked, internal = (
    cell.stock(cytosol, name, U) for name in (
        "surface_lgr4", "rspo1_lgr4_znrf3", "rspo1_lgr4_ub_znrf3", "internal_rspo1_lgr4_ub_znrf3",
    )
)
parts: tuple[Component, ...] = (
    RspoOneClearance(ligand=outside, receptor=lgr4, ligase=active, captured=captured,
                     marked=marked, donor=donor, internal=internal),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (lgr4, captured, marked, internal)}
