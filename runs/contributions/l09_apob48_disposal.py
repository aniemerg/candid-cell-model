"""Nascent apoB-48 that finds no lipid is destroyed instead of secreted.

R-HSA-174731 (Reactome release 99, Chylomicron assembly): degradation of
newly synthesized ApoB-48, citing PMID 1848237 (Davis et al. 1991), where a
large share of newly made apoB is degraded rather than secreted and lipid
availability decides the balance.

l04_apob translates apoB-48 from the edited intestinal message and lets a
lipid allotment turn it into a particle for export, with no other fate, so
protein waits indefinitely when lipid is short. Add the competing one: the
nascent protein is committed to the shared proteasome of l09_turnover at a
constant hazard, so the share that reaches a particle follows the lipid
supply and the rest is digested.

So lipid allotments now set the partition, the exported chylomicron cohort
of l01_apob100_exit sees less protein when lipid is scarce, and the
proteasome gains a client that competes with the ERAD, RQC and ligase
routes. The intestinal cohort is optional and starts at zero, so the
default cell is unchanged.

The route is lumped: no ligase, chain or retrotranslocation is assigned, and
the paper shows the degradation, not its machinery, so the commitment is
the plain proteasome encounter of this cell and spends no ubiquitin. Compare particle output
and peptide equivalents across lipid allotments. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_apob import b48
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NascentDisposal(Component):
    source = (
        "R-HSA-174731 and PMID 1848237 for the fate and for lipid supply "
        "deciding the balance. No rate is reported. Use the l09_erad "
        "0.5/(U T) proteasome encounter, half the 1/(U T) assembly "
        "coefficient of l04_apob, so at unit lipid and unit free capacity a "
        "well-supplied cell secretes most of the protein and a starved one "
        "loses most of it. The lipid is read nowhere here: the partition "
        "comes from the competition itself."
    )
    protein: Stock = reads_amount(U)
    capacity: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    encounter = parameter(0.5 / (U * T), nonnegative=True)
    give_up = cycle(rate=encounter * protein * capacity,
                    per_cycle=[spend(1, protein), spend(1, capacity), form(1, occupied)],
                    publish_extent=True)


occupied = cell.stock(cytosol, "proteasome_apob48", U)
products = cell.stock(cytosol, "apob48_peptide_equivalents", U)
# The nascent protein keeps its declaration, start and policy in l04_apob,
# and the proteasome capacity its own in l09_turnover.
parts: tuple[Component, ...] = (
    NascentDisposal(protein=b48, capacity=free, occupied=occupied).named("l09_apob48_disposal"),
    Process(bound=occupied, free=free, products=products).named("l09_process_apob48"),
    Access(pool=occupied).named("l09_proteasome_apob48_access"),
)
# Each occupied unit counts one apoB-48 chain and one proteasome slot until
# its peptides are counted.
start: dict[Stock, Quantity] = {occupied: 0 * U, products: 0 * U}
