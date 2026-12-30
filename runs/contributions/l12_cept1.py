"""Q9Y6K0 GO:0004142 and GO:0047359 (IEA 788668–9).
doi:10.1038/s41467-023-38290-2 human CEPT1 structures and micelle
assays support DAG and CDP-choline. PMC8387743 distinguishes vinyl
ether from alkyl ether lipids. Treat alkenyl activity as conditional
on an explicit acceptor pulse. No transfer of alkyl substrate kinetics.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_pitpna import er_pc
from runs.contributions.l03_slc25a36 import cmp_c
from runs.contributions.l12_pigg import dag
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CholineTransfer(Component):
    source = (
        "Assume both acceptors see the same active sites. Assign equal "
        "1 T transfer scale at unit inputs to isolate donor competition. "
        "Share one CDP-choline pool per T and allow simultaneous TMEM68 "
        "use of DAG. Assume fast leaflet exchange and buffered divalent ions."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    diacyl: Stock = reads_amount(U)
    ether: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    plasmenyl: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(donor, capacity=ceiling * donor, grant=proportional)
    partition = share(diacyl, capacity=ceiling * diacyl, grant=proportional)
    ordinary = parameter(1 / (U * U * T), nonnegative=True)
    alternative = parameter(1 / (U * U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # CEPT1 Q9Y6K0, human apparent Km 37 uM for CDP-choline, PMID 10191259, 12216837.
    # Assume 100 micromolar per U for cdp_choline. Retain the original low-substrate slope.
    apparent_cept1_donor = parameter(0.37 * U, within=(1e-8, 100000))
    synthesize = cycle(rate=(ordinary * enzyme * donor * diacyl)
                 * apparent_cept1_donor / (apparent_cept1_donor + donor),
                       per_cycle=[move(1, donor, released), move(1, diacyl, pc)], publish_extent=True)
    convert = cycle(rate=(alternative * enzyme * donor * ether)
                 * apparent_cept1_donor / (apparent_cept1_donor + donor),
                    per_cycle=[move(1, donor, released), move(1, ether, plasmenyl)], publish_extent=True)


active = cell.stock(cytosol, "er_cept1", U)
cdp_choline = cell.stock(cytosol, "cdp_choline", U)
ether = cell.stock(cytosol, "er_alkenyl_acylglycerol", U)
plasmenyl = cell.stock(cytosol, "er_plasmenylcholine", U)
reaction = CholineTransfer(enzyme=active, donor=cdp_choline, released=cmp_c,
                           diacyl=dag, ether=ether, pc=er_pc, plasmenyl=plasmenyl)
supply = synthesis(active, 0.02 * U / T, source="Assume balanced ER insertion at 1 U.")
loss = degradation(active, 0.02 / T, source="Borrow ER SCD5 lifetime 50 T.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, cdp_choline: 0 * U, ether: 0 * U, plasmenyl: 0 * U}
