"""R-HSA-5696968, PMIDs 19424180 and 23208550. Human receptor
trafficking studies support both erasers and arrestin-dependent
NEDD4 recruitment. Select transfer just after scission while ARRB2
is still bound. Return ARRB2 and the single phosphate as in the
l11_adrb2_arrb untagged route. Compare surface recovery with STX7
commitment under matched USP20 and USP33 inputs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_adrb2_arrb import entered, arrestin, phosphate_c
from runs.contributions.l09_laptm5 import nedd4
from runs.contributions.l09_usp33 import tagged, released, internal
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uchl3 import Deconjugation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ReceptorSorting(Component):
    source = (
        "Assume one precharged package per receptor, lumping HECT "
        "intermediate and rapid phosphatase access with 1 T transfer "
        "at unit ligase and donor. Keep NEDD4 available after transfer."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    commit = cycle(rate=transfer * ligase * client * donor,
                   per_cycle=[move(1, client, marked), spend(1, donor), form(1, adapter), form(1, pi)],
                   publish_extent=True)


class Usp20Editing(Deconjugation):
    source = "Match USP33 package cleavage 1/(U T), buffered water. Return receptor for recycling."


active = cell.stock(cytosol, "endosomal_usp20", U)
parts: tuple[Component, ...] = (
    Access(pool=entered).named("entered_adrb2_arrb2_access"),
    ReceptorSorting(ligase=nedd4, client=entered, donor=donor, marked=tagged, adapter=arrestin, pi=phosphate_c).named("usp20_receptorsorting"),
    Usp20Editing(enzyme=active, adduct=tagged, peptide=internal, free=released),
    synthesis(active, 0 * U / T, source="Optional endosomal cohort."),
    degradation(active, 0.05 / T, source="Borrow 20 T USP33 lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
