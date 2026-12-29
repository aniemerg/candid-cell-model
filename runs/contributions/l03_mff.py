"""OPM-P54646-Q9GZY8 PMID 26816379. Human MFF Ser155
and Ser172 numbering as reported. AMPK phosphorylates MFF
directly. Select active alpha2:beta2:gamma1 for comparison
without assigning isoform specificity. Track the inducible
fraction of DRP1 recruitment on the cytosolic face of the
mitochondrial outer membrane. Stop before oligomerization
and scission. No peroxisomal sites included.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_prkaa2_acc2 import active as muscle
from runs.contributions.l09_turnover import Access
from runs.contributions.l05_ampk_eef2k import AMPKInput, amp
from runs.contributions.l05_gamma1 import active as kinase
from runs.contributions.l10_ampk import active as beta1
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MffMark(AMPKInput):
    source = (
        "Borrow gamma1 AMP enhancement and 0.4/(U² T) basal "
        "demand per site from l05_ampk_eef2k. Pool both single "
        "marks. Double the first slope for two independent "
        "equally accessible sites. Ignore phosphate removal."
    )


class MuscleMffMark(AMPKInput):
    source = (
        "OPM-Q9UGI9-Q9GZY8. PRKAG3 regulates the alpha2:beta2:gamma3 "
        "trimer. Transfer by alpha2 as above is assumed. PMID 26542978 "
        "motivates omitting direct AMP enhancement while preserving "
        "nucleotide protection in l03_prkaa2_acc2. Use the same basal "
        "slope as for gamma1 at each site."
    )


class BetaOneMffMark(AMPKInput):
    source = (
        "OPM-Q9Y478-Q9GZY8. PRKAB1 is the scaffold. Select "
        "the shared alpha1:beta1:gamma2 cohort, assuming that "
        "alpha1 can reach both sites with the same basal activity. "
        "Use the AMP enhancement from l10_prkaa1. Total cellular "
        "beta1 abundance does not identify this active fraction."
    )


class RecruitDrp(Component):
    source = (
        "Count one DRP1 docking equivalent per doubly marked "
        "site. Assume 1/T capture at unit partner, 2 T residence. "
        "Exclude basal recruitment from this closed pulse."
    )
    receptor: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * receptor * soluble,
                 per_cycle=[move(1, receptor, bound), spend(1, soluble)], publish_extent=True)
    leave = cycle(rate=off * bound,
                  per_cycle=[move(1, bound, receptor), form(1, soluble)], publish_extent=True)


plain, one, two, drp1, docked = (
    cell.stock(cytosol, name, U) for name in (
        "mitochondrial_mff", "mitochondrial_mff_one_phosphate", "mitochondrial_mff_ps155_ps172",
        "soluble_drp1", "mitochondrial_mff_2p_drp1",
    )
)
parts: tuple[Component, ...] = (
    *(kind(trimer=pool, kinase=before, marked=after, atp=atp_c, adp=adp_c,
           signal=amp, boost=gain, activity=slope / (U * U * T)).named(label + suffix)
      for kind, pool, gain, label in (
          (MffMark, kinase, 9, "mff"),
          (MuscleMffMark, muscle, 0, "gamma3_mff"),
          (BetaOneMffMark, beta1, 9, "beta1_gamma2_mff"),
      )
      for before, after, slope, suffix in (
          (plain, one, 0.8, "_first"), (one, two, 0.4, "_second"),
      )),
    Access(pool=plain).named("mff_unmarked_access"),
    Access(pool=one).named("mff_single_access"),
    RecruitDrp(receptor=two, soluble=drp1, bound=docked),
)
# At equal MFF vary the LKB1-responsive gamma1 cohort and compare
# soluble DRP1. ATP expenditure equals one + 2*(two + docked).
start: dict[Stock, Quantity] = {plain: 0 * U, one: 0 * U, two: 0 * U, drp1: 1 * U, docked: 0 * U}
