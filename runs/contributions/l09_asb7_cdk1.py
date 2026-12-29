"""UPM-Q9H672. CDK1 blocks ASB7 in mitosis so SUV39H1 can restore H3K9me3.

PMID 40440427 (2025, human cells, abstract and UniProt Q9H672 read):
HP1 brings CUL5-ASB7 to heterochromatin, where it drives SUV39H1
degradation. In mitosis CDK1 phosphorylates ASB7, which stops it from
binding SUV39H1. SUV39H1 is then stable and H3K9me3 recovers.

l09_asb7 carried the interphase ligase and took the unphosphorylated
state as given. The nuclear cyclin B1-CDK1 of l04_rnmt_t77 now converts
the HP1alpha-tethered ligase to a form that stays docked and cannot tag,
and a phosphatase returns it. While it is blocked, free SUV39H1 is left
for the K9 methylation routes that already use that pool. Supply ASB7
and nuclear donor, vary CDK1 and compare tagged SUV39H1, free SUV39H1
and K9me3. Count ASB7 as free, docked or phospho-docked, and add the
last to the HP1alpha and K9me3 totals, with one phosphate each.

ASB7 and CDK1 pulses start at zero, so the default cell is unchanged.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_rnmt_t77 import pair as cdk1
from runs.contributions.l09_asb7 import docked
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class MitoticBlock(Component):
    source = (
        "PMID 40440427 for kinase and effect, no rate or site number in "
        "the abstract. Borrow the 1/(U U T) CDK1 scale of l04_rnmt_t77, "
        "assume 0.5/T dephosphorylation, one phosphate and complete loss "
        "of SUV39H1 binding. Assume the marked ligase keeps its HP1 "
        "contact until reset. Only the tethered pool is a substrate here. "
        "Free ASB7 also serves PSRC1 in l02b_asb7_psrc1, and an effect of "
        "this phosphate on PSRC1 has not been shown."
    )
    kinase: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    phosphorylate = cycle(rate=activity * kinase * docked * atp,
                          per_cycle=[move(1, docked, blocked), move(1, atp, adp)], publish_extent=True)
    restore = cycle(rate=reset * blocked, per_cycle=[move(1, blocked, docked), form(1, pi)])


blocked = cell.stock(nucleus, "k9me3_hp1alpha_phospho_crl5_asb7", U)
parts: tuple[Component, ...] = (
    MitoticBlock(kinase=cdk1, docked=docked, blocked=blocked, atp=atp_c, adp=adp_c,
                 pi=phosphate_c).named("l09_cdk1_blocks_asb7"),
)
start: dict[Stock, Quantity] = {blocked: 0 * U}
