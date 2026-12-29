"""Calcium takes DREAM off the NPAS4 gene, which lets NPAS4 be made.

Reactome R-HSA-9640063 (release 99): Ca2+ binds KCNIP3, in the
regulation of NPAS4 gene transcription. Carrion et al. 1999 (Nature
398:80, PMID 10078534): DREAM is a Ca2+-regulated transcriptional
repressor. It binds downstream regulatory elements and represses
there, and calcium binding is what lifts that repression. The
abstract gives no affinity, no number of ions per protein and no
rate.

New stock. KCNIP3, the DREAM protein, had none. Free nuclear KCNIP3
is declared here with one supply and one loss, and nowhere else.
Unlike most context cohorts in this cell it is supplied, held near
1 U, because the repression is the resting state: an NPAS4 gene with
no repressor on it would be the induced state by default.

Reused stocks. The element is the NPAS4 locus of l07_rest_npas4,
two measured regions at one weight each, which the REST:CoREST
complex also docks on and whose vacant weight templates the NPAS4
message; its one policy is added there with this change. The signal
is the exchangeable calcium of l01_cardiac, with its one policy in
l10_serca, read by the cardiac filament and the other calcium
routes. The message, its decay and the translation into new NPAS4
stay with l06_npas4 and l07_rest_npas4.

Model. One calcium ion binds one free KCNIP3 reversibly, so the ion
is accounted for rather than merely read: it is moved into the bound
complex and returned on release. Only the calcium-free form docks on
a vacant element, and the docked state makes no message, since the
output of l07_rest_npas4 reads the vacant weight alone. Calcium
therefore does not act on DNA here; it withdraws the repressor.

What changes, and what limits. At rest, with calcium at zero, KCNIP3
occupies the elements and the NPAS4 gene is quiet, which is why the
NPAS4 pools of l06_npas4 start empty. A calcium pulse pulls KCNIP3
into the bound form, elements return to the vacant pool, and NPAS4
message and protein rise. That protein then pairs with ARNT2 at BDNF
promoter I in l04_npas4_bdnf and with BMAL1 in l04_npas4_arntl, so a
calcium signal now reaches the BDNF transcript and the clock through
one factor: the activity dependence those two modules could only
assume. The elements are shared with REST:CoREST, so a cell holding
REST there has fewer for DREAM, and each calcium ion bound is one
not available to the filament and pump routes. Sum the vacant, REST
and DREAM states for the locus, and the free and bound forms for
KCNIP3.

Assumed. One tracked calcium ion per KCNIP3, where the protein has
four EF-hands of which three bind calcium: the single ion stands for
the set, and the relief is therefore all-or-nothing rather than
graded. The 1/(U T) binding with 2 T residence and the open-dependent
1/(U T) docking with 2 T residence are the values other contacts in
this cell use; none is measured. Cytosolic exchangeable calcium
stands for the nuclear signal, as l07_carf does for the BDNF
promoter. A 10 T lifetime for free KCNIP3 follows other free nuclear
factors, and bound or docked KCNIP3 is exempt. The downstream
regulatory elements of the paper are not distinguished from the two
regions of l07_rest_npas4. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_rest_npas4 as gene
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CalciumBinding(Component):
    source = (
        "R-HSA-9640063; PMID 10078534: DREAM is a Ca2+-regulated "
        "repressor and calcium binding lifts the repression. Track one "
        "ion per KCNIP3, standing for the three calcium-binding "
        "EF-hands. Assume 1/(U T) binding and 2 T residence; neither is "
        "measured. The ion returns on release."
    )
    factor: Stock = reads_amount(U)
    ion: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * factor * ion,
                 per_cycle=[spend(1, factor), move(1, ion, bound)], publish_extent=True)
    let_go = cycle(rate=release * bound,
                   per_cycle=[form(1, factor), move(1, bound, ion)])


class DreSilencing(PromoterBinding):
    source = (
        "PMID 10078534: DREAM binds downstream regulatory elements and "
        "represses. Only the calcium-free form docks. One KCNIP3 per "
        "element. Borrow the open-dependent 1/(U T) encounter and 2 T "
        "residence used for other promoter contacts."
    )


kcnip3, loaded, docked = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_kcnip3", "calcium_kcnip3", "npas4_dre_kcnip3",
))
# The NPAS4 locus gains a second docking here, so its one policy is
# added in its owner's file, l07_rest_npas4; exchangeable calcium keeps
# its own in l10_serca. Calcium binding, element docking and loss all
# draw free KCNIP3, so its policy is owned here. The calcium-bound and
# docked states are each drawn by one component.
parts: tuple[Component, ...] = (
    synthesis(kcnip3, 0.1 * U / T, source=(
        "Assume supply balancing loss at 1 U free KCNIP3. Repression is "
        "the resting state, so the repressor is present by default. Its "
        "amount here is not a measured quantity.")),
    degradation(kcnip3, 0.1 / T, source=(
        "Assume a 10 T lifetime for free KCNIP3, as for other free "
        "nuclear factors. Calcium-bound and docked KCNIP3 is exempt.")),
    CalciumBinding(factor=kcnip3, ion=calcium, bound=loaded).named("l04_kcnip3_calcium_binding"),
    DreSilencing(free=kcnip3, vacant=gene.vacant, bound=docked, opened=ac.opened,
                 closed=ac.closed).named("l04_npas4_dre_docking"),
    RemodelerAccess(pool=kcnip3).named("l04_free_kcnip3_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
