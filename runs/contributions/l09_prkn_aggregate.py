"""R-HSA-9641096, PMID 17846173 reports Parkin, Ubc13/Uev1a and
HDAC6-dependent sorting of misfolded DJ-1 in cell models under
proteasome stress. Restrict to an optional primed client and a
competent soluble Parkin fraction. R-HSA-9641127. Assume a
monoubiquitinated input and a representative four-Ub endpoint
for HDAC6 eligibility, not a measured binding threshold. Every
intermediate releases Parkin and the spent E2 pair before another
round. One client persists into each downstream cargo equivalent. No inference of constitutive
activity or obligatory handling of all aggregates.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pink1_ub import parkin
from runs.contributions.l09_hsf1 import client
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2v1 import charged, idle
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AggregateRecognition(Component):
    source = (
        "Assume one charged pair per Parkin, one acceptor-bearing "
        "client per encounter. Borrow UBC13 1/(U T) docking, 0.5/T "
        "escape and 1/T completion. Lump relay and one K63 linkage "
        "to a client-bound acceptor. No free diubiquitin use."
    )
    ligase: Stock = reads_amount(U)

    armed: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    # R-HSA-9641109. Reserve both proteins with the tagged
    # client until release. Borrow 1 T mean release from RCHY1.
    completed: Stock = reads_amount(U)
    dissociation = parameter(1 / T, nonnegative=True)
    empty: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)

    linkage = parameter(1 / T, nonnegative=True)

    capture = cycle(rate=encounter * armed * substrate,
                    per_cycle=[move(1, armed, held), spend(1, substrate)], publish_extent=True)
    finish = cycle(rate=linkage * held, per_cycle=[move(1, held, completed)])
    release = cycle(rate=dissociation * completed,
                    per_cycle=[move(1, completed, ligase), form(1, empty), form(1, product)],
                    publish_extent=True)


class ParkinDocking(Component):
    source = "One shared docking step for all client lengths, as in AggregateRecognition."
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    armed: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=encounter * ligase * donor,
                    per_cycle=[move(1, ligase, armed), spend(1, donor)])
    abort = cycle(rate=escape * armed, per_cycle=[move(1, armed, ligase), form(1, donor)])


armed = cell.stock(cytosol, "parkin_ube2n_ube2v1_ub", U)
substrate = cell.stock(cytosol, "primed_misfolded_dj1", U)
held = cell.stock(cytosol, "parkin_ube2n_ube2v1_ub_dj1", U)
completed = cell.stock(cytosol, "parkin_ube2n_ube2v1_tagged_dj1", U)
di = cell.stock(cytosol, "k63_diub_dj1", U)
tri = cell.stock(cytosol, "k63_triub_dj1", U)
rounds = {
    n: (cell.stock(cytosol, f"parkin_pair_dj1_ub{n}", U),
        cell.stock(cytosol, f"parkin_spent_pair_dj1_ub{n+1}", U))
    for n in (2, 3)
}
parts: tuple[Component, ...] = (
    ParkinDocking(ligase=parkin, donor=charged, armed=armed),
    AggregateRecognition(ligase=parkin, armed=armed, substrate=substrate,
                         held=held, completed=completed, empty=idle, product=di),
    *(AggregateRecognition(ligase=parkin, armed=armed, substrate=acceptor,
                           held=rounds[n][0], completed=rounds[n][1], empty=idle,
                           product=product).named(f"parkin_dj1_extend_{n}")
      for n, acceptor, product in ((2, di, tri), (3, tri, client))),
    Access(pool=armed).named("parkin_ube2n_access"),
    Access(pool=charged).named("charged_ube2n_v1_access"),
    Access(pool=parkin).named("soluble_parkin_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (armed, substrate, held, completed, di, tri)}
start.update({s: 0 * U for pair in rounds.values() for s in pair})
