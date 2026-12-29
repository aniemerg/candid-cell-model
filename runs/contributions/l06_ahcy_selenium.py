"""R-HSA-2408532, AHCY hydrolyses Se-adenosylselenohomocysteine to
selenohomocysteine. l10_cth_sec starts from a supplied hepatic
selenohomocysteine pulse and takes it through CTH and SCLY to free
selenocysteine, and l06_selenite_gsh now fills the reduced selenium pool
from selenite; what neither has is a producer for that
selenohomocysteine. AHCY is it: the same tetramer that clears SAH also
clears its selenium analogue.

What limits the step: the active AHCY tetramer of l11_ahcy, which the
SAH cycle of this cell keeps busy, and free adenosine, since the enzyme
runs in both directions and condensation back to the selenium analogue
competes with the hydrolysis, exactly as it does for SAH. How the
product is used next: selenohomocysteine goes to CTH and SCLY
(l10_cth_sec) and so to free selenocysteine, joining the selenium that
SEPHS2 activates for the selenoprotein machinery, and the adenosine
released joins the pool ENT1 and adenosine kinase handle, where it
competes with the SAH-derived adenosine.

The selenium methionine cycle before this step, dietary
selenomethionine through Se-adenosylselenomethionine and its methyl
transfers, is lumped into the inlet: the analogue arrives at a rate that
is zero by default, so nothing changes until it is switched on. That
lumping is the simplification here, and the analogue is kept apart from
the sulfur SAH pool, which this cell counts separately.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l08_ent1 import cyt as adenosine
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cth_sec import precursor
from runs.contributions.l11_ahcy import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SelenoHydrolase(Component):
    source = (
        "R-HSA-2408532 with PMID 1711890 and PMID 7305945 as its "
        "references, as recalled and not re-read here: AHCY accepts "
        "the selenium analogue of S-adenosylhomocysteine, which is how "
        "ingested selenomethionine reaches selenohomocysteine. No "
        "selenium kinetics are taken from them. Borrowed unchanged "
        "from the sulfur reaction in l11_ahcy: 1/(U T) hydrolysis and "
        "2/(U U T) condensation at unit enzyme, with enzyme-bound NAD "
        "retained and water buffered, so the two analogues differ only "
        "in which pool they draw on. Assumed: no selectivity between "
        "sulfur and selenium substrates, which no measurement here "
        "separates, and a 0 U/T default inlet standing for the "
        "selenium methionine cycle."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    selenium: Stock = reads_amount(U)
    intake = parameter(0 * U / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    condensation = parameter(2 / (U * U * T), nonnegative=True)
    enter = flow(source=external("selenium_methionine_cycle"), target=substrate, rate=intake,
                 publish_total=True)
    split = cycle(rate=hydrolysis * enzyme * substrate,
                  per_cycle=[move(1, substrate, selenium), form(1, nucleoside)],
                  publish_extent=True)
    join = cycle(rate=condensation * enzyme * nucleoside * selenium,
                 per_cycle=[move(1, selenium, substrate), spend(1, nucleoside)],
                 publish_extent=True)


# Owned here: the selenium analogue of SAH. The enzyme keeps its owner
# (l11_ahcy), selenohomocysteine keeps l10_cth_sec and cytosolic
# adenosine keeps l08_ent1 with the competition term there.
substrate = cell.stock(cytosol, "se_adenosylselenohomocysteine", U)
parts: tuple[Component, ...] = (
    SelenoHydrolase(enzyme=active, substrate=substrate, nucleoside=adenosine,
                    selenium=precursor).named("l06_ahcy_selenium_hydrolase"),
    Access(pool=substrate).named("l06_se_adenosylselenohomocysteine_access"),
)
# Switch the inlet on to drive the selenium arm from selenomethionine.
start: dict[Stock, Quantity] = {substrate: 0 * U}
