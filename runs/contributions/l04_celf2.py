"""O95319, PMID 12649496. Transfer the alpha-actinin reporter
direction to a human ACTN1 cohort permissive for either muscle or
nonmuscle exon. Assume CELF2 and PTBP1 make mutually exclusive
commitments, without inferring direct displacement from the CELF1
assay. Other regulatory branches excluded from this pulse. Track
translation separately and pool adhesion-competent products. Ignore
isoform differences in calcium response and mixed dimer preference.

Compare varying CELF2 at matched precursor and PTB for PTB available
to RAVER2 and isoform delivery. Hold messages stable. One precursor
yields one message through TAP. Each bound precursor holds one factor.
Count two translated chains per additional adhesion dimer through
syndecan and affixin capture.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_luc7l3 as choice, l06_sdc4_actn1 as adhesion, translation as tr
from runs.contributions.l12_raver2 import ptb
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ActininDimer(Component):
    source = "PMID 10481917. Assume stable antiparallel pairing and chain depletion at 1/T at unit stock."
    chain: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    join = cycle(rate=association * chain * chain,
                 per_cycle=[spend(2, chain), form(1, product)], publish_extent=True)


celf2, precursor, sm, nm, a, b, first, second = nuclear = tuple(
    cell.stock(nucleus, name, U) for name in (
        "free_celf2", "actn1_pre", "actn1_celf2", "actn1_ptb", "actn1_sm", "actn1_nm",
        "actn1_tap_sm", "actn1_tap_nm",
    )
)
ma, mb, ra, rb, chain = cyt = tuple(
    cell.stock(cytosol, "actn1_" + key, U) for key in (
        "message_sm", "message_nm", "ribosomes_sm", "ribosomes_nm", "adhesion_chain",
    )
)
parts: tuple[Component, ...] = (
    choice.Access(pool=precursor).named("actn1_splice_access"),
    *(component for label, factor, held, iso, cargo, template, busy in (
        ("sm", celf2, sm, a, first, ma, ra), ("nm", ptb, nm, b, second, mb, rb),
    ) for component in (
        choice.LucChoice(factor=factor, precursor=precursor, held=held,
                         product=iso).named("actn1_choice_" + label),
        choice.export.HostDelivery(nuclear=iso, receptor=choice.export.tap.pair, loaded=cargo,
                                   message=template).named("actn1_export_" + label),
        tr.Translation(message=template, free=tr.free, engaged=busy, product=chain).named("actn1_translate_" + label),
    )),
    ActininDimer(chain=chain, product=adhesion.dimer),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
