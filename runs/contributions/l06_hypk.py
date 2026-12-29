"""Compare HYPK pulses at equal NatA and acetyl-CoA. Free plus bound
NatA changes only by existing free-complex turnover. Both enzyme forms
feed l05_nata.completion with the same single-acetylated client.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_nata as n
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NatARegulation(Component):
    source = (
        "P41227, RHEA:50496. PMID 29754825, recombinant human NAA10-NAA15 "
        "at pH 8, 25 C: apparent Km 27 micromolar acetyl-CoA and 30 "
        "micromolar H4 peptide. These are neither intracellular U values "
        "nor affinities for general clients. Borrow donor titration ratios "
        "only: HYPK lowers kcat about 15-fold and donor Km about 14-fold. "
        "Apply to l05_nata illustrative donor half-scale and linear client "
        "law. No second correction from peptide titration. Assume one "
        "HYPK per complex, 1 T capture at unit inputs, 4 T residence, "
        "2/T availability including loss. No inference of global inhibition."
    )
    free: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    complexes = share(free, capacity=ceiling * free, grant=proportional)
    regulators = share(regulator, capacity=ceiling * regulator, grant=proportional)
    engage = cycle(rate=binding * free * regulator,
                   per_cycle=[move(1, free, bound), spend(1, regulator)])
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, free), form(1, regulator)])
    transfer = cycle(rate=(n.nata.activity / 15) * bound * chain * donor / (donor + n.nata.half / 14),
                     per_cycle=[move(1, donor, spent), move(1, chain, modified)], publish_extent=True)


hypk = cell.stock(cytosol, "free_hypk", U)
bound = cell.stock(cytosol, "naa10_naa15_hypk", U)
regulation = NatARegulation(free=n.active, regulator=hypk, bound=bound, donor=n.acetyl_coa,
                           spent=n.coa, chain=n.engaged, modified=n.modified)
supply = synthesis(hypk, 0 * U / T, source="Optional regulator pulse.")
loss = degradation(hypk, 0.1 / T, source="Borrow free NatA lifetime of 10 T.")
parts: tuple[Component, ...] = (regulation, supply, loss)
start: dict[Stock, Quantity] = {hypk: 0 * U, bound: 0 * U}
