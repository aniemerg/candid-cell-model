"""Reactome R-HSA-193821 then Human-GEM MAR01770 P17516.
Interpret historical 27-OH as (25R)26-OH throughout. Compare
SLC27A5 supply at matched trace input of 7alpha,12alpha,26-triol
4-en-3-one and varied AKR1C4. Use an optional cytosolic incoming
pulse. Assume immediate delivery of the tetrol to l06_cyp27a1.

Each C27 reaching THCA via this route spends two cytosolic NADPH
on ring reduction and two matrix NADPH plus two oxygen on the
already hydroxylated side chain. Count the shared 25R alcohol
only once. Buffer H+.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l06_akr1d1 as ring
from runs.contributions.l06_cyp27a1 import alcohol
from runs.contributions.l06_dhca_supply import alcohol as dhca_alcohol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SideHydroxylatedReduction(Component):
    source = (
        "PMID 7508385 and MAR01770. Borrow l06_akr1d1 equal "
        "0.5 U sterol affinities, 1 U NADPH scale and 1/T turnover. "
        "Use residual capacity after endogenous sterols. Neglect "
        "their displacement only for a dilute incoming tracer."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    side: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _free = enzyme * (0.5 * U) / (0.5 * U + mono + di + side)
    _scale = turnover * _free / (0.5 * U + other + substrate)
    reduce = cycle(rate=_scale * substrate * donor / (1 * U + donor),
                   per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True)


ene = cell.stock(cytosol, "7alpha_12alpha_25r_26_trihydroxycholest_4_en_3_one", U)
ketone = cell.stock(cytosol, "7alpha_12alpha_25r_26_trihydroxy_5beta_cholestan_3_one", U)
# R-HSA-193824 and MAR01771 retain the missing 12alpha-OH.
# Competition with the above branch can shift BAAT delivery toward
# chenodeoxycholate with the same 2 + 2 NADPH cost per C27 acid.
cdca_ene = cell.stock(cytosol, "7alpha_25r_26_dihydroxycholest_4_en_3_one", U)
cdca_ketone = cell.stock(cytosol, "7alpha_25r_26_dihydroxy_5beta_cholestan_3_one", U)
parts: tuple[Component, ...] = (
    SideHydroxylatedReduction(enzyme=ring.akr1d1, substrate=cdca_ene, other=ene, mono=ring.mono,
                              di=ring.diol, side=ring.triol_24s, product=cdca_ketone,
                              donor=ring.nadph, spent=ring.nadp).named("akr1d1_26_cdca"),
    SideHydroxylatedReduction(enzyme=ring.akr1c4, substrate=cdca_ketone, other=ketone, mono=ring.mono_keto,
                              di=ring.ketone, side=ring.keto_24s, product=dhca_alcohol,
                              donor=ring.nadph, spent=ring.nadp).named("akr1c4_26_cdca"),
    SideHydroxylatedReduction(enzyme=ring.akr1d1, substrate=ene, other=cdca_ene, mono=ring.mono,
                              di=ring.diol, side=ring.triol_24s, product=ketone,
                              donor=ring.nadph, spent=ring.nadp).named("akr1d1_26_cholate"),
    SideHydroxylatedReduction(enzyme=ring.akr1c4, substrate=ketone, other=cdca_ketone, mono=ring.mono_keto,
                              di=ring.ketone, side=ring.keto_24s, product=alcohol,
                              donor=ring.nadph, spent=ring.nadp).named("akr1c4_26_cholate"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ene, ketone, cdca_ene, cdca_ketone)}
