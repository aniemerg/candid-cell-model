"""REPS2 reaches RalA only through RalBP1, and the three-part complex holds both.

UPB-P11233-Q8NFH8 (UniProtKB 2026_04, Q8NFH8 SUBUNIT). PMID 9422736
(Ikeda 1998, J Biol Chem 273:814; POB1, now REPS2, isolated as a
RalBP1 partner; COS cells). The C-terminal region of REPS2 binds
RalBP1 at a domain distinct from the Ral-binding one, and Ral and
REPS2 bound RalBP1 simultaneously. No direct REPS2:RalA contact is
reported, so the queue pair is shared membership bridged by RalBP1.
The abstract does not state nucleotide dependence. GTP-RalA is used
because RalBP1 is a Ral effector.

The state that matters is RalBP1 carrying REPS2. It captures RalA-GTP
like any RalBP1, and while it does, that RalA is off the pool that the
exocyst halves, MYO1C, REPS1-primed GLUT4 protection and RalGAP share.
RalBP1 taken by REPS2 is not available to REPS1 (l11_reps1), and REPS2
taken by RalBP1 is not available to ASAP1 (l12_reps2). The regulator
whose reach changes is RalBP1. No change in its GAP chemistry toward
Cdc42 or Rac is assigned: none is reported in the source.

Reconcile locations: cytoplasmic REPS2 meets RalBP1 in the cytosol and
the pair meets membrane RalA-GTP. The same paper reports tyrosine
phosphorylation of REPS2 after EGF and binding to Grb2. Neither is
modeled here.
RALA half-lives (67.761 and 71.031 h, PMID 29449567 Data 2 row 3857)
are hepatocyte whole-cell values and add no loss here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_ralgps1 import active
from runs.contributions.l11_reps1 import effector
from runs.contributions.l12_reps2 import reps
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BridgedRalHold(Component):
    source = (
        "PMID 9422736, qualitative. Assumed: 1:1:1, with the 1/(U T) "
        "binding and 0.5/T escape that l11_reps1 gives REPS1 and "
        "RalBP1, reused for RalA-GTP capture by the pair. REPS2 joins "
        "RalBP1 first as a bookkeeping order. Held RalA keeps its GTP "
        "and must be released before GAP action. No hydrolysis here."
    )
    scaffold: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ral: Stock = reads_amount(U)
    trio: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    join = cycle(
        rate=binding * scaffold * bridge,
        per_cycle=[spend(1, scaffold), spend(1, bridge), form(1, pair)],
    )
    part = cycle(
        rate=escape * pair,
        per_cycle=[spend(1, pair), form(1, scaffold), form(1, bridge)],
    )
    capture = cycle(
        rate=binding * pair * ral,
        per_cycle=[move(1, pair, trio), spend(1, ral)],
        publish_extent=True,
    )
    release = cycle(rate=escape * trio, per_cycle=[move(1, trio, pair), form(1, ral)])


pair = cell.stock(cytosol, "reps2_ralbp1", U)
trio = cell.stock(cytosol, "reps2_ralbp1_rala_gtp", U)
# Free REPS2, free RalBP1 and RalA-GTP keep the policy each has with its
# owner or first user. The two new pools are drawn by this component alone.
parts: tuple[Component, ...] = (
    BridgedRalHold(scaffold=reps, bridge=effector, pair=pair, ral=active,
                   trio=trio).named("l12b_reps2_ralbp1_rala_hold"),
)
# Compare exocyst-locked GLUT4, REPS1 protection and ASAP1 masking at equal
# RalA-GTP and RalBP1 as REPS2 varies. Count pair and trio in the REPS2 and
# RalBP1 totals and trio in the RalA total, GTP retained.
start: dict[Stock, Quantity] = {pair: 0 * U, trio: 0 * U}
