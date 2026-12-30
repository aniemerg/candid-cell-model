"""Q86VP6. PMID 23453757 real-time SCF-FBXW7 assembly demonstrates
CAND1-assisted exchange on unneddylated CUL1-RBX1. Project competition
onto the SKP1 docking step resolved by l09_skp1. F-box identity stays
unresolved until activation. Do not import the million-fold acceleration
for intact SCF into this partial complex. CAND1-bound scaffold cannot
recruit DCUN1D5. Sum free, held and SKP1-bearing scaffold equivalents.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import delivery_sources
from runs.contributions.l09_skp1 import adaptor, scaffold, inactive
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class ScaffoldExchange(Component):
    source = (
        "Match assumed SKP1 binding 1/(U T) and release 0.5/T for "
        "equal affinities. Collapse transient joint occupancy into "
        "symmetric 1/(U T) exchange, preserving the equilibrium ratio "
        "without ATP. No access to recruited or neddylated scaffold."
    )
    factor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    skp: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=association * factor * scaffold,
                 per_cycle=[move(1, scaffold, held), spend(1, factor)])
    detach = cycle(rate=release * held, per_cycle=[move(1, held, scaffold), form(1, factor)])
    displace = cycle(rate=exchange * core * factor,
                     per_cycle=[move(1, core, held), spend(1, factor), form(1, skp)])
    replace = cycle(rate=exchange * held * skp,
                    per_cycle=[move(1, held, core), spend(1, skp), form(1, factor)],
                    publish_extent=True)


factor = cell.stock(nucleus, "available_cand1", U)
held = cell.stock(nucleus, "cand1_cul1_rbx1", U)
parts: tuple[Component, ...] = (
    ScaffoldExchange(factor=factor, scaffold=scaffold, held=held, skp=adaptor, core=inactive),
    *(Access(pool=s).named("cand1_" + key + "_access")
      for s, key in ((factor, "free"), (held, "held"), (scaffold, "cul1"), (adaptor, "skp1"))),
    synthesis(factor, 0.1 * U / T, source="Match DCUN1D5 supply for matched free cohorts."),
    degradation(factor, 0.1 / T, source="Borrow DCUN1D5 free lifetime."),
)
start: dict[Stock, Quantity] = {factor: 1 * U, held: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_cand1 = measured_lifetime("CAND1", factor)
parts = life_cand1.renew(parts)
start.update(life_cand1.start)


# Human CAND1 (UniProtKB Q86VP6, GO:0005634 nucleus, IDA, PMID 10581176) supplies
# ScaffoldExchange.
# Nuclear CAND1 participates in exchange of substrate receptors on unneddylated CUL1
# complexes. Consider free CAND1 before that exchange. PMID 21249194 and 23453757.
# Supply the exchange factor, leaving the CUL1 scaffold separate. Combine entry and attainment
# of competence in one delivery route.
# Supply the lifetime owner's arrival pool. Its renewal still chooses any early loss and
# stabilization.
# Human Protein Atlas hepatocytes, ENSG00000111530, 68.3 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 1230/400 T from the UniProt chain length. Select CAND1 in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "CAND1", life_cand1.arrival, location="nucleus", route="entry",
    resident=True, residues=1230, ncpm=68.3, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
