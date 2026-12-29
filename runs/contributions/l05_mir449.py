"""Follow a supplied NOTCH1 message to the APH1A substrate in airway cells.

Reactome R-HSA-9949534. PMID 21602795 supports miR-449 repression of
NOTCH1 in human airway epithelium. Track this family only. Use loss of
initiation competence as in l05_ago2, with no direct slicing or effect
on committed ribosomes. PMC2781502 supports ligand-dependent surface
S2 cleavage by ADAM10 upstream of gamma-secretase.

Compare equal message pulses with and without guide at permissive Delta
contact. Count loaded plus free AGO2 across guides, include engaged
NOTCH1 ribosomes in the shared total, and compare new S2 stubs delivered
to APH1A against shedding extent. Pre-existing stubs are independent.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import translation as tr
from runs.contributions.l05_ago2 import ago2
from runs.contributions.l09_aph1a import stub
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NotchRepression(Component):
    source = (
        "Borrow miR26 loading, residence and silencing rates. One guide "
        "per AGO2. Guide decay frees AGO2. Share up to 3 message pools/T "
        "with basal shortening as for CDC6."
    )
    free: Stock = reads_amount(U)
    guide: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(0.25 / T, nonnegative=True)
    repression = parameter(0.25 / (U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(message, capacity=ceiling * message, grant=proportional)
    load = cycle(rate=binding * free * guide,
                 per_cycle=[spend(1, free), spend(1, guide), form(1, loaded)])
    recycle = flow(source=loaded, target=free, rate=turnover * loaded, publish_total=True)
    silence = flow(source=message, target=inactive, rate=repression * loaded * message, publish_total=True)


class NotchProcessing(Component):
    source = (
        "Pool ER insertion, maturation and delivery into a 2 T mean delay. "
        "Assume sustained saturating neighboring Delta contact in this "
        "cohort and a unit-input S2 hazard of 1/T matching APH1A cleavage. "
        "Set cleavage to zero for absent contact. Follow shed material "
        "outside the cell without modeling its subsequent uptake."
    )
    precursor: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    shed: Stock = reads_amount(U)
    arrival = parameter(0.5 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    deliver = flow(source=precursor, target=surface, rate=arrival * precursor)
    cut = cycle(rate=cleavage * protease * surface,
                per_cycle=[spend(1, surface), form(1, remnant), form(1, shed)], publish_extent=True)


guide, loaded, message, inactive, engaged, new, surface, shed, adam10 = (
    cell.stock(cytosol, name, U) for name in (
        "mir449_family", "ago2_mir449", "notch1_mrna", "inactive_notch1_mrna",
        "notch1_ribosomes", "new_notch1", "surface_notch1", "shed_notch1", "surface_adam10",
    )
)
silencing = NotchRepression(free=ago2, guide=guide, loaded=loaded, message=message, inactive=inactive)
processing = NotchProcessing(precursor=new, surface=surface, protease=adam10, remnant=stub, shed=shed)
parts: tuple[Component, ...] = (
    silencing, processing,
    tr.MessageDecay(message=message, inactive=inactive).named("notch1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=new).named("notch1_translation"),
    synthesis(adam10, 0.05 * U / T, source="Assume steady delivery at 1 U surface protease."),
    degradation(adam10, 0.05 / T, source="Assume 20 T lifetime longer than receptor delivery."),
    # Surface ADAM10 is also held by RECK in l05_reck. One policy, owned here.
    Access(pool=adam10).named("l05_surface_adam10_access"),
)
start: dict[Stock, Quantity] = {
    guide: 0 * U, loaded: 0 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U,
    new: 0 * U, surface: 0 * U, shed: 0 * U, adam10: 1 * U,
}
