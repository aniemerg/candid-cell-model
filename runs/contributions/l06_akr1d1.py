"""At equal CYP8B1 supply compare 5beta ketone accumulation and
NADPH competition with ER hydroxylation. Each finished triol holds
one C27 skeleton and costs two NADPH beyond CYP8B1. Stop before
side-chain oxidation. No direct conversion into C24 bile acid.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_por import diol
from runs.contributions.l11_hsd3b7 import product as mono
from runs.contributions.l09_turnover import Access
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RingReduction(Component):
    source = (
        "P51857 MAR01595 RHEA:46633 PMID 7508385. PMID 24189185 "
        "human hepatic sequential AKR1D1 5beta and AKR1C4 3alpha "
        "reduction. Assume rapid ER-face access, l11_hsd3b7 sterol "
        "midpoint 0.5 U and 1/T turnover, independent NADPH midpoint "
        "1 U, buffered H+. No interconversion of epimers."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    fourth: Stock = reads_amount(U)
    fifth: Stock = reads_amount(U)
    sixth: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1/T, nonnegative=True)
    reduce_ring = cycle(rate=turnover * enzyme * substrate / (0.5*U + substrate + alternative + third + fourth + fifth + sixth)
                        * donor / (1*U + donor),
                        per_cycle=[move(1, substrate, product), move(1, donor, spent)],
                        publish_extent=True)


akr1d1, akr1c4, ketone, triol, mono_keto, bile_diol = stocks = tuple(cell.stock(cytosol, name, U) for name in (
    "active_akr1d1", "active_akr1c4", "7alpha_12alpha_dihydroxy_5beta_cholestan_3_one",
    "5beta_cholestane_3alpha_7alpha_12alpha_triol",
    "7alpha_hydroxy_5beta_cholestan_3_one", "5beta_cholestane_3alpha_7alpha_diol",
))
# MAR01740, P51857 PMID 7508385. Conditional 24S ketosterol
# input after 12alpha hydroxylation. Preserve the side chain,
# assuming the same two ring reductions as for the classical
# branch. Each new substrate competes with all other substrates
# at equal assumed affinity. One C27 tetrol costs two NADPH.
triol_24s, keto_24s, tetrol_24s = side = tuple(cell.stock(cytosol, name, U) for name in (
    "7alpha_12alpha_24s_trihydroxycholest_4_en_3_one",
    "7alpha_12alpha_24s_trihydroxy_5beta_cholestan_3_one",
    "5beta_cholestane_3alpha_7alpha_12alpha_24s_tetrol",
))
diol_24s, mono_keto_24s, reduced_24s = other = tuple(cell.stock(cytosol, name, U) for name in (
    "7alpha_24s_dihydroxycholest_4_en_3_one", "7alpha_24s_dihydroxy_5beta_cholestan_3_one",
    "5beta_cholestane_3alpha_7alpha_24s_triol",
))
# MAR01768 and MAR01769. Historical 27 denotes terminal (25R)26-hydroxylation.
# Retain preexisting side-chain oxygen through both reductions.
# The resulting alcohol can enter the second CYP27A1 stage.
triol_27, keto_27, tetrol_27, diol_27, mono_keto_27, reduced_27 = terminal = tuple(
    cell.stock(cytosol, name, U) for name in (
        "7alpha_12alpha_27_trihydroxycholest_4_en_3_one", "7alpha_12alpha_27_trihydroxy_5beta_cholestan_3_one",
        "5beta_cholestane_3alpha_7alpha_12alpha_27_tetrol",
        "7alpha_27_dihydroxycholest_4_en_3_one", "7alpha_27_dihydroxy_5beta_cholestan_3_one",
        "5beta_cholestane_3alpha_7alpha_27_triol",
    )
)
parts: tuple[Component, ...] = (
    # MAR01673 and MAR01741 share capacity with MAR01595 and MAR01740.
    Access(pool=mono).named("hsd3b7_product_access"),
    RingReduction(enzyme=akr1d1, substrate=diol, product=ketone,
                  alternative=mono, third=triol_24s, fourth=diol_24s, fifth=triol_27, sixth=diol_27,
                  donor=nadph, spent=nadp).named("akr1d1_cholate_branch"),
    RingReduction(enzyme=akr1c4, substrate=ketone, product=triol,
                  alternative=mono_keto, third=keto_24s, fourth=mono_keto_24s, fifth=keto_27, sixth=mono_keto_27,
                  donor=nadph, spent=nadp).named("akr1c4_cholate_branch"),
    RingReduction(enzyme=akr1d1, substrate=mono, product=mono_keto,
                  alternative=diol, third=triol_24s, fourth=diol_24s, fifth=triol_27, sixth=diol_27,
                  donor=nadph, spent=nadp).named("akr1d1_cdca_branch"),
    RingReduction(enzyme=akr1c4, substrate=mono_keto, product=bile_diol,
                  alternative=ketone, third=keto_24s, fourth=mono_keto_24s, fifth=keto_27, sixth=mono_keto_27,
                  donor=nadph, spent=nadp).named("akr1c4_cdca_branch"),
    RingReduction(enzyme=akr1d1, substrate=triol_24s, product=keto_24s,
                  alternative=diol, third=mono, fourth=diol_24s, fifth=triol_27, sixth=diol_27,
                  donor=nadph, spent=nadp).named("akr1d1_24s_cholate"),
    RingReduction(enzyme=akr1c4, substrate=keto_24s, product=tetrol_24s,
                  alternative=ketone, third=mono_keto, fourth=mono_keto_24s, fifth=keto_27, sixth=mono_keto_27,
                  donor=nadph, spent=nadp).named("akr1c4_24s_cholate"),
    RingReduction(enzyme=akr1d1, substrate=diol_24s, product=mono_keto_24s,
                  alternative=diol, third=mono, fourth=triol_24s, fifth=triol_27, sixth=diol_27,
                  donor=nadph, spent=nadp).named("akr1d1_24s_cdca"),
    RingReduction(enzyme=akr1c4, substrate=mono_keto_24s, product=reduced_24s,
                  alternative=ketone, third=mono_keto, fourth=keto_24s, fifth=keto_27, sixth=mono_keto_27,
                  donor=nadph, spent=nadp).named("akr1c4_24s_cdca"),
    RingReduction(enzyme=akr1d1, substrate=triol_27, product=keto_27,
                  alternative=diol, third=mono, fourth=triol_24s, fifth=diol_24s, sixth=diol_27,
                  donor=nadph, spent=nadp).named("akr1d1_27_cholate"),
    RingReduction(enzyme=akr1c4, substrate=keto_27, product=tetrol_27,
                  alternative=ketone, third=mono_keto, fourth=keto_24s, fifth=mono_keto_24s, sixth=mono_keto_27,
                  donor=nadph, spent=nadp).named("akr1c4_27_cholate"),
    RingReduction(enzyme=akr1d1, substrate=diol_27, product=mono_keto_27,
                  alternative=diol, third=mono, fourth=triol_24s, fifth=diol_24s, sixth=triol_27,
                  donor=nadph, spent=nadp).named("akr1d1_27_cdca"),
    RingReduction(enzyme=akr1c4, substrate=mono_keto_27, product=reduced_27,
                  alternative=ketone, third=mono_keto, fourth=keto_24s, fifth=mono_keto_24s, sixth=keto_27,
                  donor=nadph, spent=nadp).named("akr1c4_27_cdca"),
    *(part for enzyme in (akr1d1, akr1c4) for part in (
        synthesis(enzyme, 0 * U/T, source="Optional hepatic active AKR supply."),
        degradation(enzyme, 0.05/T, source="Assume 20 T lifetime relative to 1 T turnover."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks + side + other + terminal}
