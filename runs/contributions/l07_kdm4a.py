"""Separate loss of the third and second methyl groups on H3K36.

O75164 GO:0140681 EXP 65229 (PMID 16603238), RHEA:60236 in 65228.
Use the shared cytosolic 2-oxoglutarate, succinate and CO2 stocks under
rapid nuclear exchange, with oxygen and Fe(II) buffered as for BBOX1.
Each step returns formaldehyde. Start with no pulse and supply 1 U of
trimethylated tails to follow an illustrative subset of the four H3 sites.

PMID 31485078, mouse mesenchymal cell chromatin profiles, motivates
DNMT3A recruitment near K36me2 and DNMT3B near K36me3. Model only the
preferred signals in a limited reporter cohort. Shared docking is a
hypothesis. Neither DNA methylation nor physical exclusion is inferred.
As me3 falls the me2 recruitment opportunity can rise then fall.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.acetylation import ReaderRecruitment, DockAccess
from runs.contributions import l03_bbox1 as carbon
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class K36Loss(Component):
    source = "O75164. Equal step rates, assuming 2 T mean waiting at unit enzyme and cosubstrate."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    demethylate = cycle(
        rate=activity * enzyme * substrate * keto,
        per_cycle=[
            spend(1, substrate), spend(1, keto), form(1, product),
            form(1, succinate), form(1, gas), form(1, released),
        ],
        publish_extent=True,
    )


class K36Recruitment(ReaderRecruitment):
    source = "PMID 31485078. Reuse symmetric reader kinetics as an illustrative comparison."


kdm4a = cell.stock(nucleus, "active_kdm4a", U)
me3 = cell.stock(nucleus, "h3k36_me3", U)
me2 = cell.stock(nucleus, "h3k36_me2", U)
me1 = cell.stock(nucleus, "h3k36_me1", U)
released = cell.stock(nucleus, "kdm4a_formaldehyde", U)
docks = cell.stock(nucleus, "k36_docks", U)
a = cell.stock(nucleus, "dnmt3a_reader", U)
b = cell.stock(nucleus, "dnmt3b_reader", U)
bound_a = cell.stock(nucleus, "dnmt3a_recruited", U)
bound_b = cell.stock(nucleus, "dnmt3b_recruited", U)
start: dict[Stock, Quantity] = {
    kdm4a: 1 * U, me3: 0 * U, me2: 0 * U, me1: 0 * U, released: 0 * U,
    docks: 1 * U, a: 1 * U, b: 1 * U, bound_a: 0 * U, bound_b: 0 * U,
}


def step(substrate: Stock, product: Stock) -> K36Loss:
    return K36Loss(
        enzyme=kdm4a, substrate=substrate, product=product, keto=carbon.keto,
        succinate=carbon.succinate, gas=carbon.gas, released=released,
    ).named("remove_" + substrate.key.replace(".", "_"))


parts: tuple[Component, ...] = (
    synthesis(kdm4a, 0.25 * U / T, source="Match KDM6A reference supply."),
    degradation(kdm4a, 0.25 / T, source="Borrow illustrative KDM6A lifetime of 4 T."),
    step(me3, me2), step(me2, me1),
    DockAccess(docks=docks).named("k36_dock_access"),
    K36Recruitment(signal=me2, free=a, docks=docks, recruited=bound_a).named("dnmt3a"),
    K36Recruitment(signal=me3, free=b, docks=docks, recruited=bound_b).named("dnmt3b"),
)
