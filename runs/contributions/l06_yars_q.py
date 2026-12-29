"""Vary YARS1 at fixed Q34 input. Follow UDP-galactose use and TAT.
Count free, charged and presented states of both Tyr tRNAs. DTD1
supplies a separate recovered cohort. Each charging releases AMP and PPi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_dtd1 as tyr
from runs.contributions.l02_eef1a1 import loaded
from runs.contributions.l06_iars1 import TernaryRecruitment
from runs.contributions.l06_qtgal import acceptor, marked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TyrLoading(Component):
    source = (
        "P54577 RHEA:10220 PMID 22291016. Assume the same effective "
        "2/(U^3 T) as DTD1-recovered acceptors regardless of Q34 glycan. "
        "Assume free tRNA required by QTGAL, 2/T acceptor access."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    glycan: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(first, capacity=ceiling * first, grant=proportional)
    _rate = tyr.editing.loading * enzyme * amino * atp
    charge = cycle(rate=_rate * first, per_cycle=[move(1, first, plain), spend(1, amino),
                   move(1, atp, amp), form(1, ppi)], publish_extent=True)
    charge_gal = cycle(rate=_rate * second, per_cycle=[move(1, second, glycan), spend(1, amino),
                       move(1, atp, amp), form(1, ppi)], publish_extent=True)


plain, glycan, bound, presented = (
    cell.stock(cytosol, name, U) for name in (
        "tyr_trna_q34", "tyr_trna_galq34", "eef1a1_tyr_q34", "eef1a1_tyr_galq34",
    )
)
parts: tuple[Component, ...] = (
    TyrLoading(enzyme=tyr.yars1, amino=tyr.l_tyr, first=acceptor, second=marked,
               plain=plain, glycan=glycan, atp=tyr.atp_c, amp=tyr.amp, ppi=tyr.ppi),
    TernaryRecruitment(charged=plain, factor=loaded, bound=bound).named("tyr_q_ternary"),
    TernaryRecruitment(charged=glycan, factor=loaded, bound=presented).named("tyr_galq_ternary"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (plain, glycan, bound, presented)}


# Human-GEM 2.2.0 MAR05130 is already represented by TyrLoading.
# Resolve consumption of those charged products in R-HSA-156908.
from runs.contributions import l05_mettl18 as ribosome
from runs.contributions.l06_eef1b import inactive
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c


class TyrDelivery(Component):
    source = (
        "Reuse METTL18 1/(U T) decoding and methylated RPL3 relative "
        "rate for either explicitly presented carrier. No assumed "
        "galactose effect. One Tyr incorporated per advance. Return "
        "the corresponding free tRNA and eEF1A1-GDP plus phosphate "
        "from its bound GTP. No second aminoacylation charge."
    )
    ternary: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    fast: Stock = reads_amount(U)
    slow: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    direct = cycle(rate=ribosome.reaction.transfer * fast * ternary,
                   per_cycle=[move(1, fast, ready), move(1, ternary, returning), form(1, spent),
                              form(1, pi)], publish_extent=True)
    delayed = cycle(rate=ribosome.reaction.relative * ribosome.reaction.transfer * slow * ternary,
                    per_cycle=[move(1, slow, ready), move(1, ternary, returning), form(1, spent),
                               form(1, pi)], publish_extent=True)


parts += (
    Access(pool=ribosome.fast).named("tyr_rpl3_access"),
    Access(pool=ribosome.slow).named("tyr_methyl_rpl3_access"),
    *(part for state, carrier, label in ((bound, acceptor, "tyr_q"), (presented, marked, "tyr_galq"))
      for part in (
          Access(pool=state).named(label + "_delivery_access"),
          TyrDelivery(ternary=state, returning=carrier, fast=ribosome.fast, slow=ribosome.slow,
                      ready=ribosome.ready, spent=inactive, pi=phosphate_c).named(label + "_delivery"),
      )),
)
