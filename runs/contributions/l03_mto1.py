"""Optional cohort of otherwise mature matrix tRNA(Glu).

Q9Y2Z2 773022 (contributes_to), 773027 and RHEA:83279. PMID 29390138
traced the methylene source and demonstrated human GTPBP3-MTO1 activity
in vitro. Count active complexes, with partner supply and flavin loading
implicit. Buffer water, protons and unspecified acceptor redox pair.
Assume this last missing modification gates entry to the competent pool.
This is an upper bound on exclusion from decoding, not a measured loss
of charging. Thiolation is outside scope.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_mthfd2l import methylene
from runs.contributions.l03_ears2 import glu
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WobbleMaturation(Component):
    source = (
        "Q9Y2Z2. Assume dilute reactants with 0.25 U/T conversion at unit "
        "pools over a 4 T pulse. Proportional 2/T limits as for matrix CoA."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    fuel: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    folate = share(donor, capacity=limit * donor, grant=proportional)
    guanine = share(fuel, capacity=limit * fuel, grant=proportional)
    activity = parameter(0.25 / (U * U * U * U * T), nonnegative=True)
    modify = cycle(
        rate=activity * enzyme * precursor * amino * donor * fuel,
        per_cycle=[spend(1, precursor), spend(1, amino), spend(1, donor), spend(1, fuel),
                   form(1, ready), form(1, spent), form(1, gdp), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_gtpbp3_mto1", U)
precursor = cell.stock(matrix, "trna_glu_before_taurinomethylation", U)
taurine = cell.stock(matrix, "taurine", U)
dhf = cell.stock(matrix, "dihydrofolate", U)
gdp = cell.stock(matrix, "gdp", U)
maturation = WobbleMaturation(enzyme=active, precursor=precursor, ready=glu, amino=taurine,
                              donor=methylene, spent=dhf, fuel=gtp, gdp=gdp, pi=phosphate)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced delivery of assembled complexes.")
loss = degradation(active, 0.05 / T, source="Borrow the illustrative 20 T EARS2 lifetime.")
parts: tuple[Component, ...] = (maturation, supply, loss)
# To compare at fixed total tRNA, move some initial glu to precursor
# and supply the shared methylene-THF pulse. Taurine covers one unit.
start: dict[Stock, Quantity] = {
    active: 1 * U, precursor: 0 * U, taurine: 1 * U, dhf: 0 * U, gdp: 0 * U,
}
