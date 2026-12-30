"""GLP and G9a together write the shared K9me1 and K9me2 signals.

Q9H9B1 RHEA:60280. PMC8564726 studies recombinant G9a–GLP dimers
and nucleosomes. Select the productive heterodimer and count activity
per assembled pair, independent of the isolated ankyrin readouts in
l02_kdm3a. Assign no catalysis to those probes or free subunits.
Model separate encounters with competing K9 forms. Keep nuclear SAM
finite. The second transfer consumes a second donor.

At fixed G9a supply vary GLP. Available K9 also feeds SAGA. KDM3A
can reverse each step, and SETDB2 can use the dimethyl product.
Each held pair carries one unit of each subunit. Total K9 positions
are unchanged. Every methyl transfer releases one SAH.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import delivery_sources
from runs.contributions.l02_kdm3a import me1, me2
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_saga import k9_free
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class GLPAssembly(BAF45Binding):
    source = "PMC8564726. Assume 1/(U T) capture, 2 T residence, assembled subunits protected."


class HeterodimerWriting(Component):
    source = (
        "PMC8564726. Assume equal 1 U apparent site and donor half responses "
        "and 0.5/T turnover per pair. No assignment of steps to individual SET domains."
    )
    active: Stock = reads_amount(U)
    zero: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    _hazard = turnover * (active / (1 * U + zero + mono)) * (donor / (1 * U + donor))
    first = cycle(rate=_hazard * zero, per_cycle=[move(1, zero, mono), move(1, donor, spent)],
                  publish_extent=True)
    second = cycle(rate=_hazard * mono, per_cycle=[move(1, mono, di), move(1, donor, spent)],
                   publish_extent=True)


glp = cell.stock(nucleus, "free_ehmt1", U)
g9a = cell.stock(nucleus, "free_ehmt2", U)
active = cell.stock(nucleus, "ehmt1_ehmt2", U)
parts: tuple[Component, ...] = (
    GLPAssembly(scaffold=glp, partner=g9a, assembled=active),
    HeterodimerWriting(active=active, zero=k9_free, mono=me1, di=me2, donor=sam, spent=sah),
)
for protein in (glp, g9a):
    parts += (
        RemodelerAccess(pool=protein).named("access_" + protein.key.replace(".", "_")),
        synthesis(protein, 0.05 * U / T, source="Assume equal nuclear delivery at 0.5 U free."),
        degradation(protein, 0.1 / T, source="Assume 10 T free lifetime."),
    )
start: dict[Stock, Quantity] = {glp: 0.5 * U, g9a: 0.5 * U, active: 0 * U}


# Human EHMT1 (UniProtKB Q9H9B1, GO:0005634 nucleus, IDA, PMID 19144645) supplies GLPAssembly.
# Nuclear EHMT1 (GLP) associates with EHMT2 (G9a) for H3 lysine methylation. Consider a free
# EHMT1 chain awaiting heterodimer formation. Do not assign independent methylation to the
# free chain. PMID 19144645, PMCID PMC8564726.
# A chain enters the GLP pool. Assembly with G9a remains necessary for histone methylation.
# Combine entry and attainment of competence in one delivery route.
# Human Protein Atlas hepatocytes, ENSG00000181090, 95.6 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 1298/400 T from the UniProt chain length. Select EHMT1 in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "EHMT1", glp, location="nucleus", route="entry",
    resident=True, residues=1298, ncpm=95.6, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
