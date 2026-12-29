"""Increasing holo-MTR at fixed methyl-THF and homocysteine replenishes
SHMT1 substrate and methionine for MARS1, competing with CBS and BHMT2.
Each turn conserves folate and sulfur and transfers one methyl group.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_mthfr import methyl
from runs.contributions.l04_elp3 import met
from runs.contributions.l05_shmt1 import thf
from runs.contributions.l06_cbs import homocysteine
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MethionineRemethylation(Component):
    source = (
        "Q99707 RHEA:11172 PMID 16769880 and 17288554. Couple two "
        "successive cobalamin transfers in one complete turn. Assume "
        "replete B12 and sustained reductive maintenance of bound cofactor. "
        "Approximate two substrate waits in series by their harmonic mean "
        "with 1 U background in denominator to regularize near depletion. "
        "Assume unit stocks give 1 U/T, matching MTHFR."
    )
    holo: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    folate: Stock = reads_amount(U)
    methionine: Stock = reads_amount(U)
    encounter = parameter(3 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=encounter * holo * donor * acceptor / (1 * U + donor + acceptor),
        per_cycle=[move(1, donor, folate), move(1, acceptor, methionine)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_cobalamin_mtr", U)
reaction = MethionineRemethylation(holo=active, donor=methyl, acceptor=homocysteine,
                                   folate=thf, methionine=met)
parts: tuple[Component, ...] = (
    reaction, Access(pool=homocysteine).named("homocysteine_access"),
    synthesis(active, 0.05 * U / T, source="Assume balanced holoenzyme supply at 1 U."),
    degradation(active, 0.05 / T, source="Borrow illustrative 20 T MTHFR lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
