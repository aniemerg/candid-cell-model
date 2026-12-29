"""R-HSA-1605724, a sialidase hydrolyzes the saposin B:GM3 complex.
GM3 is where GM2 cleavage ends in this cell (l02_gm2a) and nothing took
it further, so it accumulated. This is the step that drains it: saposin
B, already released from prosaposin and already presenting GM1 to GLB1
(l02_psap), also presents GM3, and the CTSA-protected NEU1 of
l02_pa6_neu1 takes its sialic acid, leaving lactosylceramide.

What limits the step: the saposin B dimer, now shared with GM1
presentation, and the CTSA:GLB1:NEU1 site, shared with the complex
N-glycan trimming that module runs. How the product is used next:
lactosylceramide joins the pool that the GA1 and GA2 routes also reach
(l09_ga1, l06_gm2a_ga1) and the released sialic acid joins the
lysosomal Neu5Ac that SLC17A5 exports, so draining GM3 feeds both the
neutral lipid route and the sialic acid salvage.

Reactome puts a phosphatidylethanolamine in the activator complex. This
cell's PE pools are leaflet- and compartment-specific and its lysosomal
membrane lipid is not resolved, so that PE stays implicit here and is
not debited. NEU4 is absent from this cell; NEU1 stands in for the
listed pair, which overstates how much of this a NEU1-only cell does.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_gm2a import gm3
from runs.contributions.l02_pa6_neu1 import active
from runs.contributions.l02_psap import dimer
from runs.contributions.l05_slc17a5 import lumen as sialic
from runs.contributions.l09_gla import laccer, lysosome
from runs.nuclear_inventory import cell


class SapBGm3Presentation(Component):
    source = (
        "The event's references (PMID 3136930, 1756715, 8985184, "
        "8591035) support saposin B as a general glycolipid activator "
        "and sialidase action on GM3, as recalled and not re-read "
        "here; no affinity or rate is taken from them. Borrowed: the "
        "1/(U T) capture and 1/T turnover at a 0.5 U bound midpoint "
        "that l02_psap and l09_gm1 use for saposin B and GM2A "
        "presentation, so this branch differs from them only in the "
        "lipid and the enzyme. Assumed: one dimer per lipid, the "
        "activator returns on cleavage, one Neu5Ac per GM3, and the "
        "same local presentation without extraction into the cavity "
        "that l02_psap assumes. Acidity and water buffered."
    )
    lipid: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    bind = cycle(rate=capture * lipid * carrier,
                 per_cycle=[move(1, lipid, bound), spend(1, carrier)])
    cut = cycle(rate=turnover * enzyme * bound / (half + bound),
                per_cycle=[spend(1, bound), form(1, residual), form(1, sugar), form(1, carrier)],
                publish_extent=True)


# Owned here: the saposin B:GM3 complex. GM3 keeps its owner (l02_gm2a),
# where only its own cleavage forms it and this is its first consumer;
# the saposin B dimer keeps l02_psap, where its policy is added with this
# change; the NEU1 site, lysosomal Neu5Ac and lactosylceramide keep
# l02_pa6_neu1, l05_slc17a5 and l09_gla.
bound = cell.stock(lysosome, "saposin_b_gm3", U)
parts: tuple[Component, ...] = (
    SapBGm3Presentation(lipid=gm3, carrier=dimer, bound=bound, enzyme=active, residual=laccer,
                        sugar=sialic).named("l06_sapb_gm3_presentation"),
)
# Each bound unit holds one dimer and one backbone, counted in both.
start: dict[Stock, Quantity] = {bound: 0 * U}
