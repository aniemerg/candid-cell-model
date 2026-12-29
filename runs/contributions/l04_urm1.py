"""Competing fates of the existing charged URM1 pool.

Q9BTM9 GO:0097163, GO:0034227 and GO:0032447. Human conjugation assays
(PMID 21209336) motivate a second use of thiocarboxylated URM1 on protein
acceptors. Keep the existing MOCS3 and CTU1/2 reactions as sole owners
of charging and tRNA transfer. Their mcm5U cohort can represent cytosolic
lysine, glutamine or glutamate substrates (PMID 19017811).

Count conjugate equivalents including all sulfur diverted to this route,
without assigning the sulfur's final chemical location. One conditional
acceptor per URM1 and no recovery over 4 T. Model capture by already
reactive sites with a nominal 1/T hazard at unit acceptor abundance,
comparable to CTU at unit ATP, target and enzyme. No stress induction
or endogenous conjugation rate is inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_mocs3 as m
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class UrmPartition(Component):
    source = "Q9BTM9. Use the same two-pool-per-T ceiling as sulfur allocation."
    charged: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    conjugated: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(charged, capacity=ceiling * charged, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(
        rate=association * charged * acceptor,
        per_cycle=[spend(1, charged), spend(1, acceptor), form(1, conjugated)],
        publish_extent=True,
    )


acceptor = cell.stock(cytosol, "urm1_reactive_protein_sites", U)
conjugated = cell.stock(cytosol, "urm1_conjugated_sites", U)
partition = UrmPartition(charged=m.urm_s, acceptor=acceptor, conjugated=conjugated)
parts: tuple[Component, ...] = (partition,)
# No added reactive sites in the baseline sulfur-pulse scenario.
start: dict[Stock, Quantity] = {acceptor: 0 * U, conjugated: 0 * U}
