"""Human DHRS4, Q9BTZ2 rows 652750-51, RHEA:22944.

PMID 18571493, human enzyme at pH 7.4, 5beta-dihydrotestosterone
turnover 5/min versus 0.41/min for testosterone (UniProt Q9BTZ2).
Select the former and the human 3beta product (PMID 19056333).
No endogenous steroid supply or conversion from minutes to T inferred.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_decr2 import nadp, nadph, peroxisome
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SteroidReduction(Component):
    source = (
        "Assume accessible matrix substrate and a reducing pulse with little "
        "product. Buffer H+. Match DECR2 request at unit enzyme, steroid "
        "and donor to make competition visible. Synthetic mobilization "
        "limit of one NADPH pool per T. No cofactor import."
    )
    enzyme: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    diol: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    allocation = share(donor, capacity=ceiling * donor, grant=proportional)
    reduce = cycle(rate=turnover * enzyme * ketone * donor,
                   per_cycle=[move(1, ketone, diol), move(1, donor, spent)], publish_extent=True)


enzyme = cell.stock(peroxisome, "active_dhrs4", U)
ketone = cell.stock(peroxisome, "dihydrotestosterone_5beta", U)
diol = cell.stock(peroxisome, "androstane_5beta_3beta_17beta_diol", U)
reaction = SteroidReduction(enzyme=enzyme, ketone=ketone, diol=diol, donor=nadph, spent=nadp)
# DHRS4 forms a 4-chain enzyme. Mature DHRS4 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
dhrs4_assembly = homomer(
    "DHRS4", peroxisome, enzyme, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q9BTZ2 (DHRS4), RHEA:19257. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(dhrs4_assembly.chain, 0.05 * U / T, source="Assume matrix delivery balancing 1 U.")
loss = degradation(enzyme, 0.05 / T, source="Borrow 20 T mean lifetime from DECR2.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# Add equal ketone and diene pulses. One diol accounts for one NADPH
# equivalent diverted from unsaturated acyl-CoA processing.
start: dict[Stock, Quantity] = {enzyme: 1 * U, ketone: 0 * U, diol: 0 * U}
parts = (*parts, *dhrs4_assembly.parts)
start.update(dhrs4_assembly.start)
