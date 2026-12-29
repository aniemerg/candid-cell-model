"""DTX4-recruited ARRB2 commits ligand-free surface NOTCH1 to lysosomal sorting.

Reactome R-HSA-1980118 (release 99, BlackBoxEvent, inferred):
NOTCH1:DTX:ARRB + Ub -> Ub-NOTCH1:DTX:ARRB at the plasma membrane, with
an unidentified ubiquitin ligase. PMID 16284625 (Drosophila Kurtz, Deltex
and Notch: trimeric complex, Notch ubiquitination and lower Notch protein)
is the only event reference. Reactome notes that this step has not been
studied directly in mammals, so direction is transferred and every rate
is assumed. The preceding contacts R-HSA-1980122 (DTX binds NOTCH1) and
R-HSA-1980123 (DTX recruits ARRB) are included only as reversible
one-to-one bindings that supply the trimer.

Select DTX4 (Q9Y2E6) and ARRB2 from the event's alternatives because
their pools exist. Apply to a ligand-free cohort. Both pools start
empty and are supplied only as optional pulses by their owners, so the
route is silent by default. The mammalian arrestin, ARRDC1 and ITCH
route (PMID 23886940) stays in l09_arrdc1 and shares the sorted pool.

Compare, at equal surface NOTCH1 and DTX4, with and without ARRB2:
S2 stubs from l05_mir449 reaching APH1A, DTX4 left for ligand-dependent
tagging in l09_dtx4, ARRB2 left for AVPR2 and ADRB2, and lysosomal
arrival. Implemented without execution. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_mir449 import surface
from runs.contributions.l09_arrdc1 import sorted_pool
from runs.contributions.l09_dtx4 import active
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_serpinb13 import idle, loaded
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_avpr2_arrb import arrestin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DeltexArrestinSorting(Component):
    source = (
        "R-HSA-1980118 with R-HSA-1980122 and R-HSA-1980123, PMID "
        "16284625 fly evidence. Assumed, replaceable values: 1 T "
        "encounter at unit partner and 2 T residence for both "
        "contacts, borrowed from the l09_numb_itch and l09_arrdc1 "
        "contacts. Ligase unresolved in the event. Assume the bound "
        "DTX4 RING passes one precharged package per effective tag "
        "at 1/(U T), as in l09_dtx4, with chain length not "
        "resolved. Assume one dynamin GTP per uptake at 1/(U T) as "
        "for l09_numb_itch. DTX4 and ARRB2 are retained through "
        "tagging and both return at entry. Discharged E2 is outside "
        "the package pool. Water buffered."
    )
    receptor: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    arrestin: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    sorted_pool: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    uptake = parameter(1 / (U * T), nonnegative=True)
    # Reuse: either escape returns the receptor and its partner intact.
    dock = cycle(rate=docking * receptor * ligase,
                 per_cycle=[move(1, receptor, pair), spend(1, ligase)])
    undock = cycle(rate=escape * pair,
                   per_cycle=[move(1, pair, receptor), form(1, ligase)])
    recruit = cycle(rate=recruitment * pair * arrestin,
                    per_cycle=[move(1, pair, trimer), spend(1, arrestin)], publish_extent=True)
    leave = cycle(rate=departure * trimer,
                  per_cycle=[move(1, trimer, pair), form(1, arrestin)])
    # Commitment: the event itself, then release of both partners.
    tag = cycle(rate=transfer * trimer * donor,
                per_cycle=[move(1, trimer, marked), spend(1, donor)], publish_extent=True)
    enter = cycle(rate=uptake * marked * motor,
                  per_cycle=[move(1, marked, sorted_pool), move(1, motor, idle),
                             form(1, gdp), form(1, pi), form(1, ligase), form(1, arrestin)],
                  publish_extent=True)


pair, trimer, marked = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_dtx4_notch1", "surface_arrb2_dtx4_notch1", "surface_arrb2_dtx4_ub_notch1",
))
route = DeltexArrestinSorting(
    receptor=surface, ligase=active, pair=pair, arrestin=arrestin, trimer=trimer, donor=donor,
    marked=marked, motor=loaded, idle=idle, gdp=gdp, pi=phosphate_c, sorted_pool=sorted_pool,
).named("l09b_dtx4_arrb2_notch1")
# Surface NOTCH1, DTX4, ARRB2, packages and loaded dynamin keep their
# owners' policies. Only the two new intermediates with two exits each
# get one here.
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("l09b_dtx4_notch1_access"),
    Access(pool=trimer).named("l09b_arrb2_dtx4_notch1_access"),
)
# Pair holds one NOTCH1 and one DTX4, protected from free DTX4 loss.
# Trimer adds one ARRB2, marked adds one package. The sorted receptor
# keeps one effective tag into l09_arrdc1 delivery, which charges one
# fusion-ready lysosome slot.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
