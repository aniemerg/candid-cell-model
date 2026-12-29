"""Q96BJ3 (AIDA). AIDA blocks Axin-mediated JNK activation by breaking
up the Axin homodimer. This cell had Axin only in its Wnt arm, so the
JNK arm is added here first: two mobile Axin and one MEKK1 form a
JNK-competent set that activates MKK4 and MKK7 with ATP, and AIDA
splits that set back into its parts.

At matched mobile Axin and MEKK1 vary AIDA and compare the Axin-MEKK1
sets, active MKK4 and MKK7 with JNK priming downstream of them, and
the mobile Axin left for LRP6, APC and tankyrase. What sets activity
is the dimeric Axin scaffold, and the consumers are the two MAP2Ks.
MEKK1 starts at zero with optional supply, so the Wnt modules see no
change unless this arm is switched on. AIDA is retained and its brief
hold on one Axin is not counted, because the reported effect spares
beta-catenin signaling. The C2 domain lipid binding and the reported
role of AIDA in ER-associated degradation are left out, not set to zero.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cdk14 import axin
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_lzk import resting as four, active as mkk4
from runs.contributions.l12_mlk3 import resting as seven, active as mkk7
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AxinJnkScaffold(Component):
    source = (
        "PMID 10575011 (Zhang 1999, Axin overexpressed in 293T cells) "
        "Axin binds MEKK1 through a domain apart from its Wnt sites, "
        "JNK activation needs Axin dimerization through its C "
        "terminus, and MKK4 and MKK7 act downstream of MEKK1. No rate "
        "or stoichiometry is reported. Assumed: two Axin and one "
        "MEKK1 per competent set, formed in one lumped step at "
        "1/(U U T) with 2 T residence, and MEKK1 on monomeric Axin "
        "left out as inactive. Borrowed: the dilute MAP3K scale "
        "0.5/(U U T) for each MAP2K with its two ATP, as in l06_relt. "
        "The set is retained through every transfer. Phosphate stays "
        "on the MAP2K."
    )
    scaffold: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    resting_four: Stock = reads_amount(U)
    active_four: Stock = reads_amount(U)
    resting_seven: Stock = reads_amount(U)
    active_seven: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pairing = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    relay = parameter(0.5 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=pairing * scaffold * scaffold * kinase,
                     per_cycle=[spend(2, scaffold), spend(1, kinase), form(1, competent)],
                     publish_extent=True)
    disperse = cycle(rate=off * competent,
                     per_cycle=[spend(1, competent), form(2, scaffold), form(1, kinase)])
    to_mkk4 = cycle(rate=relay * competent * resting_four * atp,
                    per_cycle=[move(1, resting_four, active_four), move(2, atp, adp)],
                    publish_extent=True)
    to_mkk7 = cycle(rate=relay * competent * resting_seven * atp,
                    per_cycle=[move(1, resting_seven, active_seven), move(2, atp, adp)],
                    publish_extent=True)


class DimerDisruption(Component):
    source = (
        "PMID 17681137 (Rui 2007, cultured cells and zebrafish "
        "embryos) Aida binds Axin and blocks Axin-mediated JNK "
        "activation by disrupting Axin homodimerization, in a pathway "
        "independent of Wnt signaling. No rate is reported. Assumed: "
        "1/(U T) splitting of a competent set at unit AIDA, twice its "
        "own dispersal rate, returning both Axin and MEKK1."
    )
    antagonist: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    disruption = parameter(1 / (U * T), nonnegative=True)
    split = cycle(rate=disruption * antagonist * competent,
                  per_cycle=[spend(1, competent), form(2, scaffold), form(1, kinase)],
                  publish_extent=True)


# Owned here: MEKK1, the Axin-MEKK1 set and AIDA. Mobile Axin, both
# MAP2Ks and ATP keep their owners and their one policy each (the Axin
# share in l06_pth, resting_mkk4_access in l10_mlk1, resting_mkk7_access
# in l10_map3k3). Count two Axin and one MEKK1 per competent set.
mekk1, competent, aida = states = tuple(
    cell.stock(cytosol, label, U) for label in ("free_mekk1", "axin_dimer_mekk1", "free_aida")
)
parts: tuple[Component, ...] = (
    AxinJnkScaffold(scaffold=axin, kinase=mekk1, competent=competent, resting_four=four,
                    active_four=mkk4, resting_seven=seven, active_seven=mkk7, atp=atp_c,
                    adp=adp_c).named("l06_aida_axin_jnk_scaffold"),
    DimerDisruption(antagonist=aida, competent=competent, scaffold=axin,
                    kinase=mekk1).named("l06_aida_dimer_disruption"),
    Access(pool=mekk1).named("l06_aida_free_mekk1_access"),
    Access(pool=competent).named("l06_aida_axin_mekk1_access"),
    synthesis(mekk1, 0 * U / T, source="Optional MEKK1 supply that switches the Axin JNK arm on."),
    degradation(mekk1, 0.1 / T, source="Assume 10 T free lifetime. Scaffolded form protected."),
    synthesis(aida, 0 * U / T, source="Optional AIDA supply. No Translation makes it yet."),
    degradation(aida, 0.05 / T, source="Assume 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
