"""R-HSA-1307802. IMS oxidation precedes human COX17 copper transfer.

DOI 10.1038/s41598-017-17259-4 motivates a one-bridge intermediate.
Require MIA40 for initial oxidation. For the second, leave oxidant
identity open and count a finite two-electron acceptor explicitly.
DOI 10.1073/pnas.0800019105 in vitro human proteins supports Cu(I)
and electron transfer from two-bridge COX17 to oxidized SCO1. Stop
with fully oxidized COX17. No inferred COX2 insertion or recharging.
PMID 21059946 supports MIA40-dependent trapping and folding.
Count one mixed disulfide in the encounter and one intramolecular
disulfide after resolution. Compare available CHCHD4 for TIM9
as the mixed-state lifetime varies. No selective proteolysis
inferred from structural stability. Include held in both totals.
Use matrix only as an IMS index as for l02_gfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_gfer import oxidized, reduced
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Cox17Relay(Component):
    source = (
        "Match TIM9 1/(U T) oxidative encounter. Assume 1 T mixed-state residence. Use the same "
        "illustrative scale for completion, Cu(I) loading from an "
        "accessible IMS equivalent and transfer to oxidized SCO1. "
        "Closed pulses, proton and copper ligand exchange implicit."
    )
    incoming: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ox: Stock = reads_amount(U)
    red: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    copper: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    sco: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    first = parameter(1 / (U * T), nonnegative=True)
    resolution = parameter(1 / T, nonnegative=True)
    second = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(1 / (U * T), nonnegative=True)
    engage = cycle(rate=first * incoming * ox,
                   per_cycle=[move(1, incoming, held), spend(1, ox)])
    fold = cycle(rate=resolution * held,
                 per_cycle=[move(1, held, one), form(1, red)], publish_extent=True)
    complete = cycle(rate=second * one * acceptor,
                     per_cycle=[move(1, one, two), move(1, acceptor, spent)])
    load = cycle(rate=binding * two * copper,
                 per_cycle=[move(1, two, loaded), spend(1, copper)])
    transfer = cycle(rate=delivery * loaded * sco,
                     per_cycle=[move(1, loaded, three), move(1, sco, holo)], publish_extent=True)


incoming, one, two, loaded, three, copper, sco, holo, acceptor, spent = states = tuple(
    cell.stock(matrix, "ims_" + name, U) for name in (
        "cox17_reduced", "cox17_one_ss", "cox17_two_ss", "cox17_cui", "cox17_three_ss",
        "accessible_cui", "sco1_oxidized", "sco1_cui", "cox17_acceptor", "cox17_acceptor_reduced",
    )
)
held = cell.stock(matrix, "ims_chchd4_cox17_mixed_disulfide", U)
parts: tuple[Component, ...] = (
    Cox17Relay(held=held, incoming=incoming, one=one, two=two, loaded=loaded, three=three,
               ox=oxidized, red=reduced, copper=copper, sco=sco, holo=holo,
               acceptor=acceptor, spent=spent),
)
# Add incoming to equal positive copper, SCO1 and acceptor pulses.
# Compare TIM9 oxidation. Copper + loaded + holo stays constant.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, held)}
