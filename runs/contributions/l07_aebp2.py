"""Exchange the CPX-2329 accessory set for AEBP2 and resolve H3K27 steps.

R-HSA-5638332 describes one SAM transfer at precursor K28 (mature K27).
Mol Cell S1097276518302223 reports AEBP2 stimulation and successive
methylation states. Use a stimulatory AEBP2 cohort only. PMC41372031
reviews alternative SUZ12 partner configurations. Assume PHF19 and EPOP
are displaced together. Return PHF19 to its shared pool. Reserve one
released EPOP alongside each active unit for reassembly of CPX-2329,
without assigning it to the AEBP2 complex. No JARID2 requirement inferred.

Compare 0 and 0.5 U initial AEBP2 with equal SAM. Count the exchanged
state with EZH2 and common sets. New mono and dimethyl intermediates
sequester sites from acetylation, but only completion contributes to
the existing pooled CDYL2/PRC1 signal. Three completed transfers cost
three SAM and release three SAH. Original pooled writing and clearance
retain their coarser interpretation. Ignore intermediate loss over a pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import bound2, cell, marked, nucleus, specific2, unmarked


class AebpExchange(Component):
    source = "R-HSA-5638332. Borrow CPX-2329 assembly and return scales at 1 U partners."
    factor: Stock = reads_amount(U)
    original: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    phf19: Stock = reads_amount(U)
    replace = parameter(1 / (U * T), nonnegative=True)
    reverse = parameter(0.5 / (U * T), nonnegative=True)
    capture = cycle(
        rate=replace * original * factor,
        per_cycle=[spend(1, original), spend(1, factor), form(1, active), form(1, phf19)],
    )
    restore = cycle(
        rate=reverse * active * phf19,
        per_cycle=[spend(1, active), spend(1, phf19), form(1, factor), form(1, original)],
    )


class AebpTransfer(Component):
    source = (
        "R-HSA-5638332. Assume equal distributive encounters at the "
        "l07_kmt2a scale for each step. No fitted stimulation factor."
    )
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * site * donor,
        per_cycle=[spend(1, site), spend(1, donor), form(1, product), form(1, spent)],
        publish_extent=True,
    )


aebp2 = cell.stock(nucleus, "free_aebp2", U)
active = cell.stock(nucleus, "ezh2_core_aebp2", U)
me1 = cell.stock(nucleus, "h3k27_me1", U)
me2 = cell.stock(nucleus, "h3k27_me2", U)
start: dict[Stock, Quantity] = {aebp2: 0 * U, active: 0 * U, me1: 0 * U, me2: 0 * U}
exchange = AebpExchange(factor=aebp2, original=bound2, active=active, phf19=specific2)
parts: tuple[Component, ...] = (
    exchange, RemodelerAccess(pool=aebp2).named("aebp2_access"),
    # AEBP2 exchange here and the DNMT3A carrier of l04_prc2_dnmt3a both
    # draw the assembled core, so its one policy sits here with the owner.
    RemodelerAccess(pool=active).named("ezh2_core_aebp2_access"),
    pt.synthesis(aebp2, 0 * U / T, source="Optional stimulatory accessory pool."),
    pt.degradation(aebp2, 0.05 / T, source="Assume free lifetime of 20 T as for GBAF."),
    *(AebpTransfer(
        enzyme=active, site=site, product=product, donor=sam, spent=sah,
    ).named("aebp2_" + step) for step, site, product in (
        ("mono", unmarked, me1), ("di", me1, me2), ("tri", me2, marked),
    )),
)
