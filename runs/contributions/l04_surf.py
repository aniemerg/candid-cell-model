"""Account for limiting release factors on eligible host messages.

R-HSA-927832. Represent eRF1/eRF3 engagement on a qualifying
UPF3B-EJC particle before SMG1C joins. This is bookkeeping for a
concerted encounter, not an assertion about recruitment order. eRF1
comes from the JMJD4 cohort (PMID 24486019). Allow either chemical
form and retain its identity until release. No assumed hydroxylation
advantage. The existing post-termination cohort excludes the GTP cost
of translation termination. Assume one eRF3 and one UPF1 per encounter.

Use unit encounter hazards at unit partners. On SMG1C capture the
release factors return, and the particle proceeds to phosphorylation.
The alternative handoff in l10_upf3b remains. Count both intermediates
with UPF1, UPF3B, EJC and message. Kinase is retained only after docking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_ejc_smg1 as downstream, l04_smg1 as nmd
from runs.contributions import l10_jmjd4 as erf, l10_upf3b as selection
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReleaseAccess(Component):
    source = "Assume two available pools per T as for junction handoff."
    available: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=ceiling * available, grant=proportional)


class ReleaseEncounter(Component):
    source = "R-HSA-927832. Release-factor binding competes with the basal handoff."
    selected: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * U * T), nonnegative=True)
    engagement = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(
        rate=binding * first * third * reader * selected,
        per_cycle=[spend(1, first), spend(1, third), spend(1, reader), spend(1, selected),
                   form(1, intermediate)],
    )
    engage = cycle(
        rate=engagement * intermediate * enzyme,
        per_cycle=[spend(1, intermediate), spend(1, enzyme), form(1, first), form(1, third),
                   form(1, docked)], publish_extent=True,
    )


erf3 = cell.stock(cytosol, "available_erf3", U)
plain = cell.stock(cytosol, "erf1_erf3_upf1_ejc_rna", U)
hydroxylated = cell.stock(cytosol, "oh_erf1_erf3_upf1_ejc_rna", U)
parts: tuple[Component, ...] = (
    ReleaseAccess(available=erf.free).named("erf1_access"),
    ReleaseAccess(available=erf3).named("erf3_access"),
    ReleaseAccess(available=selection.bound).named("termination_ejc_access"),
    *(ReleaseEncounter(
        selected=selection.bound, reader=nmd.upf1, first=factor, third=erf3,
        intermediate=intermediate, enzyme=nmd.active, docked=downstream.docked,
    ).named(name) for name, factor, intermediate in (
        ("erf1_encounter", erf.free, plain), ("oh_erf1_encounter", erf.modified, hydroxylated),
    )),
)
# Match the original closed eRF1 pulse.
start: dict[Stock, Quantity] = {erf3: 0.25 * U, plain: 0 * U, hydroxylated: 0 * U}
