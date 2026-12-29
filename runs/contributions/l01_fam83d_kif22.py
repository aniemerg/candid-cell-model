"""Q9H4H8 FAM83D (CHICA, SACK1D) and Q14807 KIF22 (Kid). Vary mitotic
FAM83D at fixed KIF22 and CDK1 and compare Kid on the spindle, the
lattice left accessible to katanin, and the free Kid left for CDK1
Thr463 marking, which draws on the same pool (l01_kif22).

PMID 18485706 (Santamaria 2008, Curr Biol; human cells, mitotic
spindle): CHICA is a spindle protein that mediates localization of the
chromokinesin Kid to the mitotic spindle, and cells without it show
Kid off the spindle. Demonstrated: the Kid contact and the
localization it mediates. Assumed: 1:1 capture, every rate below, and
that a CHICA-delivered Kid joins the same spindle-bound state that the
direct lattice capture of l01_kif22 fills.

Mechanism written here. One FAM83D takes one unmarked free Kid, and
the pair loads onto accessible polymer, giving one spindle-bound Kid
and returning FAM83D, which can carry another. A Kid held by FAM83D is
not free, so it is also out of reach of CDK1 Thr463 marking while
held; that is the availability effect. The lattice equivalent is spent
as in l01_kif22, so this route and the direct one compete for polymer
and both count the occupied lattice once.

Not modeled: the HURP contact of FAM83D reported in the same work,
with no HURP in the cell, and any force or chromosome attachment,
which l01_kif22 also leaves out. Both are unknowns and not zeros.
Optional mitotic cohort, empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_kif22 import bound, free
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChicaDelivery(Component):
    source = (
        "PMID 18485706 gives the contact and the direction, no rate. "
        "Assumed: 1/(U T) capture of free Kid and 0.5/T release, the "
        "l01_kif22 lattice values, so CHICA competes with the lattice "
        "for free Kid on equal terms; and 1/(U T) loading of the pair "
        "onto accessible polymer, equal to the direct capture, so the "
        "assisted route adds a second way in without being faster per "
        "encounter. FAM83D is returned on loading and is retained."
    )
    factor: Stock = reads_amount(U)
    kid: Stock = reads_amount(U)
    carried: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    spindle: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    hold = cycle(rate=capture * factor * kid,
                 per_cycle=[move(1, factor, carried), spend(1, kid)])
    drop = cycle(rate=release * carried,
                 per_cycle=[move(1, carried, factor), form(1, kid)])
    deliver = cycle(rate=loading * carried * lattice,
                    per_cycle=[move(1, carried, factor), spend(1, lattice), form(1, spindle)],
                    publish_extent=True)


# Owned here: mitotic FAM83D and the FAM83D:Kid pair. Free and
# spindle-bound Kid keep their owner, l01_kif22, and free Kid its one
# policy there (the access share of KidPartition), under which this
# capture competes with lattice binding and CDK1 marking. The polymer
# keeps its owner. FAM83D carries its own policy because the capture
# competes with its loss.
factor = cell.stock(cytosol, "mitotic_fam83d", U)
carried = cell.stock(cytosol, "fam83d_kif22", U)
parts: tuple[Component, ...] = (
    ChicaDelivery(factor=factor, kid=free, carried=carried, lattice=polymer,
                  spindle=bound).named("l01_fam83d_delivers_kif22"),
    Access(pool=factor).named("l01_mitotic_fam83d_access"),
    synthesis(factor, 0 * U / T, source=(
        "Optional mitotic FAM83D pulse, off by default. No Translation makes "
        "it yet. The mitotic amount is unknown and not zero."
    )),
    degradation(factor, 0.05 / T, source=(
        "Assume a 20 T free lifetime. The only loss of FAM83D. A FAM83D "
        "carrying Kid is protected."
    )),
)
start: dict[Stock, Quantity] = {factor: 0 * U, carried: 0 * U}
