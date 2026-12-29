"""At matched incoming tagged receptor, compare Hrs capture, lysosomal
arrival and PI3P available for Phafin2 with or without unmasked LST2.
One recruited LST2 holds one PI3P until dissociation. Cargo retains
its own ubiquitin in the shared TRAK1 route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_plekhf2 import PhafinRecruitment
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_inpp4a import product
from runs.contributions.l12_trak1 import early, hrs, trak, bound
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LstRecruitment(PhafinRecruitment):
    source = (
        "Q9HCC9 PMID 19460345 human LST2 localization depends on "
        "ubiquitin status. Select a deubiquitinated FYVE-accessible "
        "cohort only. Borrow Phafin2 one-site reversible recruitment "
        "at 1/(U T) with 2 T residence. No tag cycling in this pulse."
    )


class LstSorting(Component):
    source = (
        "PMID 19460345 endosomal LST2 favors EGFR degradation. "
        "Represent the effect as additional access to the existing "
        "Hrs-TRAK1 route. No direct binding inferred. Adopt Phafin2 "
        "1 U half-response, limiting additional selection to the "
        "unit-input 1/T scale. Exclude recycling regulation by TRIM3."
    )
    effector: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    recruit = cycle(rate=encounter * cargo * reader * partner * effector / (1 * U + effector),
                    per_cycle=[move(1, cargo, captured), spend(1, reader), spend(1, partner)],
                    publish_extent=True)


mobile = cell.stock(cytosol, "unmasked_lst2", U)
held = cell.stock(cytosol, "endosomal_lst2_pi3p", U)
parts: tuple[Component, ...] = (
    LstRecruitment(inhibitor=mobile, partner=product, bound=held),
    LstSorting(effector=held, cargo=early, reader=hrs, partner=trak, captured=bound),
    Access(pool=mobile).named("unmasked_lst2_access"),
    synthesis(mobile, 0 * U / T, source="Optional supply of unmasked LST2."),
    degradation(mobile, 0.05 / T, source="Assume free lifetime like Phafin2, 20 T."),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, held: 0 * U}
