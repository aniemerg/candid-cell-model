"""Reactome R-HSA-6782879 is already catalyzed by l12_tyw2.tyw3.
Human UniProt A2RUC4 identifies yW-72 as the substrate of TYW5.
Track OHyW* before LCMT2 completion, retaining the iron-loaded enzyme.
Borrow BBOX1's illustrative 0.5 U/T at unit inputs, now requiring
explicit oxygen as well as shared cytosolic 2-oxoglutarate."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.bridge_supply import assemble_supply
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l12_tyw2 import late
from runs.contributions.l03_bbox1 import keto, gas, succinate
from runs.contributions.l10_maoa import oxygen


class WyosineHydroxylation(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    hydroxylate = cycle(
        rate=activity * active * late * keto * oxygen,
        per_cycle=[spend(1, late), spend(1, keto), spend(1, oxygen),
                   form(1, intermediate), form(1, succinate), form(1, gas)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_tyw5", U)
intermediate = cell.stock(cytosol, "trna_phe_ohyw_star", U)
reaction = WyosineHydroxylation(
    active=active,
    intermediate=intermediate,
    late=late,
    keto=keto,
    gas=gas,
    succinate=succinate,
    oxygen=oxygen,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    intermediate: 0 * U,
}


# Human TYW5, UniProtKB 2026_04 A2RUC4. Delay cytosolic competence by one effective folding
# step.
# UniProtKB A2RUC4, RHEA:37899, reviewed subunit annotation, PMID 20972222.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
tyw5_assembly, expression_birth = assemble_supply(
    parts, "TYW5", active, cytosol, ((1, 1, 2),),
    route="folding", existing_message=True, shared=False,
    association=0.5 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="TYW5 precursor loss is illustrative. UniProtKB A2RUC4 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
