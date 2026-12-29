"""A SETDB2-associated final methyl transfer and HP1 occupancy.

Q96T68 GO:0046974 IDA 633173 and GO:0140947 IEA 633175–6.
PMID 20404330, KMT1F immunoprecipitates from 293T cells with H3K9me2
peptide and methyl donor, and evidence for cooperation with SUV39H1.
Represent effective SETDB2-associated activity, without assigning an
isolated enzyme rate or assuming that peptide kinetics hold on chromatin.
Borrow the KMT2A transfer scale. Both writers draw from the same SAM.

Initialize a 1 U dimethylated subset by moving 1 U from l07_saga.k9_free
to me2. Keep free K9 + K9ac + me1 + me2 + me3 + both occupied states at 4 U.
No lower methyl states are silently supplied. The two HP1 pools are
illustrative binding equivalents. Restrict the readout to me3 recruitment
without ruling out recognition of me2. No direct silencing law is inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_kmt2a as donor
from runs.contributions.l02_kdm3a import me2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class FinalMethyl(Component):
    source = "Q96T68 RHEA:60288. One SAM per H3K9me2 converted."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    write = cycle(
        rate=activity * enzyme * substrate * sam,
        per_cycle=[spend(1, substrate), spend(1, sam), form(1, product), form(1, sah)],
        publish_extent=True,
    )


class HP1Binding(Component):
    source = "PMC2888436. Assume exclusive contact per tail and symmetric reader exchange."
    reader: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * reader * tail,
        per_cycle=[spend(1, reader), spend(1, tail), form(1, bound)],
    )
    detach = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, reader), form(1, tail)],
    )


active = cell.stock(nucleus, "setdb2_associated_activity", U)
me3 = cell.stock(nucleus, "h3k9_me3", U)
alpha = cell.stock(nucleus, "hp1_alpha", U)
beta = cell.stock(nucleus, "hp1_beta", U)
bound_a = cell.stock(nucleus, "hp1_alpha_k9me3", U)
bound_b = cell.stock(nucleus, "hp1_beta_k9me3", U)
start: dict[Stock, Quantity] = {
    active: 1 * U, me3: 0 * U, alpha: 0.5 * U, beta: 0.5 * U,
    bound_a: 0 * U, bound_b: 0 * U,
}
writer = FinalMethyl(enzyme=active, substrate=me2, product=me3, sam=donor.sam, sah=donor.sah)
parts: tuple[Component, ...] = (
    synthesis(active, 0.05 * U / T, source="Match KMT2A-scale effective assembly."),
    degradation(active, 0.05 / T, source="Assume KMT2A-scale lifetime of 20 T."),
    RemodelerAccess(pool=me2).named("k9_dimethyl_access"),
    writer, RemodelerAccess(pool=me3).named("hp1_tail_access"),
    HP1Binding(reader=alpha, tail=me3, bound=bound_a).named("hp1_alpha"),
    HP1Binding(reader=beta, tail=me3, bound=bound_b).named("hp1_beta"),
)
