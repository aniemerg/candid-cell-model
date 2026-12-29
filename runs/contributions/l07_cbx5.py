"""A SUMO1-dependent route into the existing HP1alpha-H3K9me3 pool.

R-HSA-4615933, PMID 27426629 (SUV39H1 enhancement independent of
its methyltransferase activity), PMID 22388734 (mouse SENP7). Assume
pericentric RNA is permissive in the selected cohort and model efficient
capture followed by editing into ordinary HP1 occupancy. This tests a
retention hypothesis, without making SENP7 obligatory for basal binding.

The tagged reader and its transient contact each hold one SUMO1.
Include the contact in K9me3 balance. Editing returns SUMO1 and
the existing bound_a form, which can dissociate via l07_setdb2.
Both contact types temporarily exclude HP1beta and KDM4 enzymes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_setdb2 import alpha, me3, bound_a
from runs.contributions.l07_stk38 import suv39h1
from runs.contributions.l09_arf import charged, free, released
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PericentricHp1(Component):
    source = (
        "Assume unit-input 1/T SUMO transfer as for PIAS1. Optional "
        "fraction selects the SUV39H1-enhanced route. Double basal "
        "capture and dissociation rates to represent rapid targeting "
        "with transient residence. Borrow ARF 0.5/T editing at 1 U SENP7."
    )
    competent: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    mark: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    fraction = parameter(0, within=(0, 1))
    k = parameter(1 / (U * U * T), nonnegative=True)
    on = parameter(2 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    edit = parameter(0.5 / (U * T), nonnegative=True)
    transfer = cycle(rate=fraction * k * competent * reader * loaded,
                     per_cycle=[move(1, reader, tagged), move(1, loaded, empty)])
    dock = cycle(rate=on * tagged * mark,
                 per_cycle=[spend(1, tagged), spend(1, mark), form(1, contact)])
    detach = cycle(rate=off * contact,
                   per_cycle=[spend(1, contact), form(1, tagged), form(1, mark)])
    retain = cycle(rate=edit * protease * contact,
                   per_cycle=[move(1, contact, retained), form(1, sumo)], publish_extent=True)


senp7 = cell.stock(nucleus, "active_senp7", U)
tagged = cell.stock(nucleus, "sumo1_hp1_alpha", U)
contact = cell.stock(nucleus, "sumo1_hp1_alpha_k9me3", U)
parts: tuple[Component, ...] = (
    PericentricHp1(competent=suv39h1, reader=alpha, loaded=charged, empty=free, tagged=tagged,
                   mark=me3, contact=contact, protease=senp7, retained=bound_a, sumo=released),
    RemodelerAccess(pool=alpha).named("hp1_alpha_access"),
    RemodelerAccess(pool=contact).named("sumo_hp1_contact_access"),
    synthesis(senp7, 0.05 * U / T, source="Assume arrival sustaining unit SENP7."),
    degradation(senp7, 0.05 / T, source="Borrow SUV39H1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {senp7: 1 * U, tagged: 0 * U, contact: 0 * U}
