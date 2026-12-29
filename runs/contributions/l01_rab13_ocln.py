"""P51153 with P61006 through JRAB/MICAL-L2 (Q8IY33). PMID 16525024,
MTD-1A epithelial cells: JRAB binds Rab13-GTP and mediates endocytic
recycling of occludin, not of transferrin receptor. PMC2262956: Rab8A
and Rab13 are alternative JRAB partners, Rab8A for E-cadherin, Rab13
for occludin. PMID 15528189: occludin is continuously internalized
and returned, and GTP-locked Rab13 blocks the return.

l01_micall2 already holds the two alternative contacts and gives the
Rab8A contact its E-cadherin cargo. Give the Rab13 contact its own
cargo. Rab13 and Rab8A share JRAB membership as competitors. No
Rab13:Rab8A complex or direct binding is represented.

Occludin is new here, an optional polarized-epithelium cohort that
starts empty. Supply junctional occludin, then vary Rab13-GTP or
Rab8A-GTP at fixed JRAB. Compare junctional occludin, surface CDH1
return and cortical GLUT4 capture. The carrier holds one JRAB, one
Rab13-GTP and one occludin. Return releases JRAB, leaves Rab13 with
GDP and forms one Pi, as in the l11_rab13 handoff.

PMID 35579278 EV2 Table 3 hepatocyte totals, RAB13 1.6e5 (row 4555)
and RAB8A 5e5 copies (row 4821), favor Rab8A about threefold. They
do not give junctional or GTP-loaded fractions and set no U here.
PMID 29449567 RAB8A half-lives near 56 h are not applied. Existing
routes own Rab8A loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_micall2 import free, reserved
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_rab13 import inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OccludinReturn(Component):
    source = (
        "PMIDs 16525024 and 15528189 give dependence and direction, "
        "no rate constants used here. Assumed: one occludin per "
        "Rab13-JRAB pair, loading 1/(U T) and 1 T return borrowed "
        "from the Rab8A E-cadherin return, constitutive uptake "
        "0.1/T. Hydrolysis is coupled to completed return because "
        "GTP-locked Rab13 blocks it. Vesicle fusion, actinin-4 and "
        "motor energy are lumped into the return step. Water and "
        "protons buffered."
    )
    ready: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    uptake = parameter(0.1 / T, nonnegative=True)
    internalize = cycle(rate=uptake * surface, per_cycle=[move(1, surface, cargo)])
    load = cycle(rate=capture * ready * cargo,
                 per_cycle=[move(1, cargo, loaded), spend(1, ready)])
    recycle = cycle(rate=transit * loaded,
                    per_cycle=[move(1, loaded, surface), form(1, resting), form(1, effector),
                               form(1, pi)],
                    publish_extent=True)


junctional, internal, loaded = states = tuple(cell.stock(cytosol, name, U) for name in
    ("junctional_ocln", "recycling_endosome_ocln", "rab13_jrab_ocln"))
parts: tuple[Component, ...] = (
    OccludinReturn(ready=reserved, cargo=internal, loaded=loaded, surface=junctional,
                   resting=inactive, effector=free, pi=phosphate_c).named("l01_rab13_jrab_ocln_return"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
