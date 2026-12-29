"""Connect K18 acetylation to H3K36me2 via enhancer-associated NSD1.

Q96L73 RHEA:60308 and PMID 21196496 support K36 methylation.
PMID 37402365 identifies recognition of p300-dependent H3K18ac in
mouse ESCs. Use the pooled p300/CBP K18ac signal as an enhancer
proxy and assume shared acetyl docking. No same-tail requirement.
Resolve only the mark-responsive branch. Keep pause release separate
from the methyl transfer because coactivation can be catalytic-independent.

Compare equal K36me0 and K18 donor cohorts with variable NSD1 supply.
One recruited enzyme reserves one docking slot, competing with YEATS4
and BRD4. Two separate methyl events reach the DNMT3A recruitment
signal. Count one SAH per step and conserve K36 positions across the
existing NSD2 and KDM routes.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import acetylation as ac
from runs.contributions.l07_ehmt1 import HeterodimerWriting
from runs.contributions.l07_k18 import k18ac
from runs.contributions.l07_k36_cycle import me0
from runs.contributions.l07_kdm4a import me1, me2
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class NSD1Recognition(ac.ReaderRecruitment):
    source = "PMID 37402365. Borrow shared reader capture and release kinetics."


class NSD1Writing(HeterodimerWriting):
    source = (
        "Q96L73. Reuse competing mono and dimethyl transfer equations "
        "for one active NSD1 per dock, assuming 1 U half responses "
        "and 0.5/T limiting turnover. No dimer requirement."
    )


free = cell.stock(nucleus, "available_nsd1", U)
bound = cell.stock(nucleus, "enhancer_nsd1", U)
start: dict[Stock, Quantity] = {free: 0.5 * U, bound: 0 * U}
parts: tuple[Component, ...] = (
    synthesis(free, 0.05 * U / T, source="Assume replacement of free enzyme at 0.5 U."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime and bound protection."),
    RemodelerAccess(pool=free).named("nsd1_access"),
    RemodelerAccess(pool=me0).named("h3k36_me0_access"),
    NSD1Recognition(signal=k18ac, free=free, docks=ac.free_ac_docks, recruited=bound),
    NSD1Writing(active=bound, zero=me0, mono=me1, di=me2, donor=sam, spent=sah),
)
