"""Alternate NOTCH1 input to APH1A during sustained Delta contact.

Q9Y2E6. PMID 28611181 reports ligand-dependent DTX4 tagging,
bilateral endocytosis and evidence for intracellular ADAM10 action.
Keep l05_mir449 surface cleavage in competition. Supply DTX4,
loaded dynamin and endosomal ADAM10 only for the contacted cohort.
Compare stub production with different RAB14 recycling activity.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_mir449 import surface, stub
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_serpinb13 import loaded, idle, gdp, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rab14 import inside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class NotchEntry(Component):
    source = (
        "Assume one donor package per DTX4-bound receptor and one "
        "dynamin GTP equivalent per receiver-side uptake. Sender "
        "cost outside boundary. Assume receptor tag removal with S2 "
        "processing, keeping released tags separate. Unit encounter "
        "scales from l09_cdh1_tag and l05_mir449. Water buffered."
    )
    receptor: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ectodomain: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    uptake = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=transfer * receptor * ligase * donor,
                per_cycle=[move(1, receptor, tagged), spend(1, ligase), spend(1, donor)])
    enter = cycle(rate=uptake * tagged * motor,
                  per_cycle=[move(1, tagged, internal), form(1, ectodomain),
                             move(1, motor, idle), form(1, gdp), form(1, pi)])
    cut = cycle(rate=cleavage * internal * protease,
                per_cycle=[move(1, internal, stub), form(1, fragment),
                           form(1, ligase), form(1, released)], publish_extent=True)


active, tagged, internal, external, fragment, released = (
    cell.stock(cytosol, name, U) for name in (
        "available_dtx4", "surface_dtx4_ub_notch1", "endosomal_dtx4_ub_notch1_tm",
        "neighbor_notch1_ectodomain", "endosomal_notch1_s2_fragment", "released_dtx4_packages",
    )
)
route = NotchEntry(receptor=surface, ligase=active, donor=donor, tagged=tagged, motor=loaded,
                   idle=idle, gdp=gdp, pi=phosphate_c, ectodomain=external, internal=internal,
                   protease=inside, stub=stub, fragment=fragment, released=released)
parts: tuple[Component, ...] = (
    route, Access(pool=surface).named("surface_notch1_access"),
    Access(pool=active).named("dtx4_access"),
    synthesis(active, 0 * U / T, source="Optional ligand-contact pulse."),
    degradation(active, 0.1 / T, source="Borrow idle CBLL1 10 T lifetime."),
)
# Tagged and internal hold one ligase and one package each. Follow
# the intracellular domain through both states into shared stubs.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, tagged, internal, external, fragment, released)}
