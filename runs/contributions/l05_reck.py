"""O95980 RECK. Surface RECK is split between WNT7 and the sheddase ADAM10.

The coreceptor role is already present: l06_wnt7a lets RECK protect
WNT7A and hand it with GPR124 to FZD4 and LRP6 (PMID 28289266,
PMID 30026314). That module owns the RECK stock.

Distinct step added here. RECK is also a membrane-anchored protease
inhibitor. Muraguchi et al. 2007 (Nat Neurosci 10:838; mouse cortex and
cell assays) reported that RECK binds ADAM10 and inhibits its shedding
of Notch ligands. Borrowed across species and tissue.

Recruited partner: surface ADAM10, the l05_mir449 sheddase that cuts
NOTCH1 at S2 and is read by the betacellulin, collagen XVII and JAG1
routes. Held ADAM10 is given no activity, the limiting case of the
reported inhibition. Second step affected, in both directions: less
free sheddase for those substrates, and less free RECK to protect
WNT7A while ADAM10 holds it. Release returns both.

One ADAM10 per RECK is assumed. RECK forms dimers and also inhibits
MMP2, MMP9 and MMP14, none of which is resolved here. With no RECK
supplied nothing moves, so the default cell is unchanged.

Compare NOTCH1 S2 stubs at equal sheddase, and WNT7A delivery at equal
ligand, across RECK input. Illustrative, untested.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_mir449 import adam10
from runs.contributions.l06_wnt7a import reck
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SheddaseHold(Component):
    source = (
        "O95980, Nat Neurosci 10:838. No inhibition constant is "
        "converted. Borrowed: the 1/(U T) encounter and 2 T residence "
        "that l06_wnt7a uses for RECK with WNT7A, so the two partners "
        "compete on equal terms. Assumed: full inhibition while held "
        "and protection of held ADAM10 from its first-order loss."
    )
    inhibitor: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    hold = cycle(rate=capture * inhibitor * protease,
                 per_cycle=[move(1, protease, held), spend(1, inhibitor)], publish_extent=True)
    free = cycle(rate=release * held,
                 per_cycle=[move(1, held, protease), form(1, inhibitor)])


held = cell.stock(cytosol, "surface_reck_adam10", U)
route = SheddaseHold(inhibitor=reck, protease=adam10, held=held).named("l05b_reck_adam10_hold")
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {held: 0 * U}
