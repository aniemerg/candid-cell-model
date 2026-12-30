"""Hepatic pulse. P21549 GO:0008453 IDA 202060, RHEA:24248.
UniProt P21549 Function and Subcellular location (PMID 10960483):
human peroxisomal forward flux. Keep matrix HOGA1 glyoxylate separate.
Count active PLP-loaded dimer equivalents, with retained cofactor and
two half-reactions lumped. Glyoxylate carbon exits as glycine, alanine
carbon as pyruvate and its nitrogen passes to glycine.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l11_lat2 import alanine
from runs.contributions.l05_shmt1 import glycine
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeroxisomalTransfer(Component):
    source = (
        "Assume net equilibration of small solutes via unresolved transport. "
        "Equal effective volumes, slow alanine exchange to limit diversion "
        "from charging and LAT2, 2 T mean glycine residence under cytosolic "
        "sink conditions. Assume unsaturated 1 T processing at unit inputs."
    )
    donor: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    exchange = parameter(0.1 / T, nonnegative=True)
    export = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(local, capacity=ceiling * local, grant=proportional)
    enter = flow(source=donor, target=local, rate=exchange * donor)
    leave = flow(source=local, target=donor, rate=exchange * local)
    transfer = cycle(rate=activity * active * local * acceptor,
                     per_cycle=[move(1, local, keto), move(1, acceptor, product)],
                     publish_extent=True)
    deliver = flow(source=product, target=exported, rate=export * product, publish_total=True)


ala = cell.stock(peroxisome, "alanine", U)
enzyme = cell.stock(peroxisome, "active_agxt_dimer", U)
glyoxylate = cell.stock(peroxisome, "glyoxylate", U)
pyruvate = cell.stock(peroxisome, "pyruvate", U)
gly = cell.stock(peroxisome, "glycine", U)
agxt = PeroxisomalTransfer(donor=alanine, local=ala, active=enzyme, acceptor=glyoxylate,
                           keto=pyruvate, product=gly, exported=glycine)
# AGXT forms a 2-chain enzyme. Mature AGXT counts particles.
# Scale the nominal particle supply by its number of chains.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
agxt_assembly = homomer(
    "AGXT", peroxisome, enzyme, ((1, 1, 2),),
    particles=True, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.01 / T,
    source=("UniProtKB P21549 (AGXT), RHEA:22852. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(agxt_assembly.chain, 2 * (0.02 * U / T), source="Assume maturation and import balance 1 U active.")
loss = degradation(enzyme, 0.02 / T, source="Synthetic 50 T mean lifetime, slow against exchange.")
parts: tuple[Component, ...] = (agxt, supply, loss)
# Illustrative glyoxylate pulse and initially empty product cohorts.
start: dict[Stock, Quantity] = {
    ala: 0 * U, enzyme: 1 * U, glyoxylate: 1 * U, pyruvate: 0 * U, gly: 0 * U,
}
parts = (*parts, *agxt_assembly.parts)
start.update(agxt_assembly.start)
