"""Assemble the SS18:SMARCA2 alternative on the same BICRA core.

R-HSA-9933236, PMID 30343899. Select SMARCA2, ACTL6A and SS18.
Give one new matched ACTB:BCL7A allotment per motor, excluding
chains already committed to GBAF. Binding order is illustrative.
At hepatocyte totals of 17200 SMARCA2 and 12900 SMARCC1 (PMID
35579278), two C1 per core bound the maximal assembly at 6450 before
other uses. Protein half-lives of 25.696–27.216 h and 23.554–28.184 h
(PMID 29449567) cannot determine free nuclear exchange rates.

Offer 0.5 U each ACTL6A and ACTB:BCL7A at fixed ncBAF core. Vary
SS18 and follow PHF10 allocation, SMARCA4 recruitment to the remaining
cores and opening. Each assembled motor holds one SMARCA2 and returns
intact after each opening, spending ATP and yielding ADP and phosphate.
All intermediate subunits remain reserved until the corresponding
dissociation. Unpaired ACTB:BCL7A is a closed pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions.l07_ncbaf import NcBafStep, core
from runs.contributions.l07_np_precursor import ss18
from runs.contributions.l07_npbaf import actl6a
from runs.contributions.l07_pbaf import RemodelerAccess, smarca2
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import acetylated, brd4_bound, cell, nucleus


class BrmOpening(Component):
    source = (
        "Assume the same acetyl-directed opening as GBAF and same BRD4 "
        "aid. Borrow l07_nbaf one ATP per effective transition and rapid "
        "adenylate exchange. Match GBAF at 1 U ATP."
    )
    motor: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    remodel = cycle(rate=activity * motor * closed * atp * (acetyl / (1 * U)) * (1 + 2 * reader / (1 * U)),
                    per_cycle=[move(1, closed, opened), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


partners, arm, partial, motor, active = (
    cell.stock(nucleus, key, U) for key in (
        "matched_actb_bcl7a", "actb_bcl7a_actl6a", "smarca2_actb_bcl7a_actl6a",
        "smarca2_actb_bcl7a_actl6a_ss18", "ncbaf_bicra_brd9_smarca2",
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (partners, arm, partial, motor, active)}
parts: tuple[Component, ...] = (
    *(NcBafStep(scaffold=x, partner=y, assembled=z).named(f"brm_ncbaf_{i}")
      for i, (x, y, z) in enumerate(((partners, actl6a, arm), (arm, smarca2, partial),
                                    (partial, ss18, motor), (motor, core, active)))),
    *(RemodelerAccess(pool=s).named("brm_access_" + s.key.replace(".", "_"))
      for s in (actl6a, ss18, arm, partial, motor)),
    BrmOpening(motor=active, acetyl=acetylated, reader=brd4_bound, closed=ac.closed,
               opened=ac.opened, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
