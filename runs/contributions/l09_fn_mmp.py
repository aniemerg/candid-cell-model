"""R-HSA-1566981. PMID 26069638 compares intact human plasma
fibronectin cleavage at neutral pH. Borrow only the rank MMP13
and MMP14 highest, then MMP3 and MMP1. Use the existing MMP14
mobile FN comparison and distinguish product sets by enzyme.
Compare decorin and collagen consumption when FN competes for MMPs.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_mmp15 import surface as fifteen
from runs.contributions.l02_mmp1 import active as one
from runs.contributions.l01_mmp7 import active as seven
from runs.contributions.l02_mmp10 import active as ten, gelatin, peptides, GelatinCapture
from runs.contributions.l09_mmp3 import active as three
from runs.contributions.l02_mmp13 import CollagenaseThree, active as thirteen
from runs.contributions.l10_tgm2 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SolubleFnCut(CollagenaseThree):
    source = (
        "Assume differences attributable to capture and halve the "
        "unit-input hazard per rank from 1/T for MMP13. All release "
        "one enzyme and one fragment set after an assumed 5 T as "
        "for MMP14. Exclude subsequent fragment processing."
    )


# R-HSA-2533944. PMID 2548603 shows active human stromelysin-2
# degrades fibronectin and gelatin. Borrow stromelysin-1 capture
# for intact FN only. MMP10 on gelatin retains its own faster rate.
# Each held FN temporarily removes one MMP10 from gelatin processing.
# P09237 UniProtKB, PMID 2550050. Add mature matrilysin on mobile
# FN and denatured type I material. Borrow MMP10 scales for both
# substrates pending comparative rates. MMP7 was outside the FN
# ranking experiment. Count both held pools toward MMP7, excluding
# them from cadherin shedding and decorin mobilization until release.
# P51511 PMID 9461298, soluble recombinant MT2 catalytic domain.
# Assume mobile FN reaches membrane MMP15 before matrix assembly.
# Borrow surface perlecan 1/(U T) capture and 5 T residence.
# Occupancy excludes the same enzyme from pro-MMP2 activation.
routes = (("mmp15", fifteen, 1), ("mmp7", seven, 0.5), ("mmp1", one, 0.25), ("mmp3", three, 0.5),
          ("mmp10", ten, 0.5), ("mmp13", thirteen, 1))
held = {name: cell.stock(cytosol, name + "_held_mobile_fn", U) for name, _, _ in routes}
sets = {name: cell.stock(cytosol, name + "_mobile_fn_fragment_sets", U) for name, _, _ in routes}
parts: tuple[Component, ...] = tuple(
    SolubleFnCut(free=e, substrate=free, held=held[name], product=sets[name],
                 capture=k / (U * T)).named("mobile_fn_" + name) for name, e, k in routes
)
# Each held unit counts once toward its enzyme and the original FN pulse.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*held.values(), *sets.values())}

gelatin_bound = cell.stock(cytosol, "mmp7_held_gelatin_i", U)
parts += (
    GelatinCapture(free=seven, substrate=gelatin, held=gelatin_bound,
                   product=peptides, finish=1 / T).named("mmp7_gelatin_i"),
)
start[gelatin_bound] = 0 * U
