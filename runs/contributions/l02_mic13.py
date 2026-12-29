"""CPX-6141, R-HSA-8949606. PMID 27479602 links MIC13 to the
MIC10 subassembly and mammalian crista junctions. Select the full
seven-member cohort. Use one functional allotment each, without
assigning absolute MIC10 oligomer size. Follow inner membrane sites
indexed in matrix as in l03_mib, with no soluble matrix exchange.
The MIC60 set includes CHCHD6 (MIC25). CHCHD3 (MIC19) is still
needed downstream before the shared SAMM50 contact can form.

Replace preloaded core with free units and vary MIC13 at fixed
MIC19 and TOMM40. Compare curved contacts and TOMM40 insertion.
Count one MIC13 in each MIC10 module, core, MICOS, MIB and PERM1
contact. Whole hepatic APOOL half-lives 208.689 and 201.15 h
(PMID 29449567) cannot set free MIC13 turnover in T.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_mib import core
from runs.contributions.l09_asdurf import Complementation
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InnerScaffoldLoading(Complementation):
    source = (
        "Use l03_mib 1 T unit encounters throughout. Group MIC26 "
        "and MIC27 as a matched set on this fully occupied branch. "
        "Assembly order is bookkeeping before MIC19 engagement."
    )


ten, thirteen, apolipoproteins, sixty, seed, module = states = tuple(
    cell.stock(matrix, "inner_membrane_" + name, U) for name in (
        "micos10", "micos13", "apoo_apool_sets", "immt_chchd6_sets",
        "mic10_mic13", "mic10_mic13_mic26_mic27",
    )
)
parts: tuple[Component, ...] = (
    InnerScaffoldLoading(subunit=thirteen, partners=ten, complete=seed).named("mic13_loading"),
    InnerScaffoldLoading(subunit=apolipoproteins, partners=seed, complete=module).named("mic26_mic27_loading"),
    InnerScaffoldLoading(subunit=module, partners=sixty, complete=core).named("mic10_mic60_join"),
    Access(pool=thirteen).named("mic13_recruitment"),
    synthesis(thirteen, 0 * U/T, source="Optional imported inner membrane MIC13 supply."),
    degradation(thirteen, 0.05/T, source="Assume 20 T mean lifetime before assembly."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
