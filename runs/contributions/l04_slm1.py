"""R-HSA-8849032, PMID 15471878. Nuclear PTK6 phosphorylation
inhibits SLM1 RNA binding. Track one effective phosphotyrosine,
site unknown. PMC3912522 supports SLM1-dependent AS4 exclusion
in mouse Purkinje cells. Apply this direction to a conditional
human neuronal RNA pulse. Nuclear kinase overlap is a scenario,
not a claim of constitutive activity in those cells.

Compare matched NRXN1 precursor and SLM1 with and without nuclear
PTK6 for AS4-negative RNA delivered via TAP. Count one regulator
in either engaged state and one kinase in docked. Assume no return
of phospho-SLM1 over the pulse. Exclude mature receptor trafficking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l04_sam68 as shared, translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Slm1Mark(Component):
    source = "Match Sam68 1 T transfer at unit ATP with rapid nucleotide exchange."
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(rate=activity * bound * atp,
                     per_cycle=[move(1, bound, marked), move(1, atp, adp), form(1, kinase)],
                     publish_extent=True)


class As4Choice(shared.splice.NeuralChoice):
    source = "Reuse 1 T choices at unit partners. Factor-directed output here excludes AS4."


free, docked, marked, precursor, bound, minus, plus = (
    cell.stock(nucleus, name, U) for name in (
        "free_slm1", "ptk6_slm1", "slm1_py", "nrxn1_precursor",
        "slm1_nrxn1", "nrxn1_as4_minus", "nrxn1_as4_plus",
    )
)
targets = {
    name: (rna, cell.stock(nucleus, "tap_nrxn1_" + name, U),
           cell.stock(cytosol, "nrxn1_message_" + name, U),
           cell.stock(cytosol, "nrxn1_inactive_" + name, U))
    for name, rna in (("minus", minus), ("plus", plus))
}
parts: tuple[Component, ...] = (
    Access(pool=free).named("slm1_access"),
    Access(pool=docked).named("slm1_docked_access"),
    Access(pool=precursor).named("nrxn1_splice_access"),
    # Borrow 2/(U T) binding and 0.5/T release from Sam68.
    CapPartner(cap=free, partner=shared.kinase, occupied=docked).named("ptk6_slm1_bind"),
    Slm1Mark(bound=docked, marked=marked, kinase=shared.kinase, atp=atp_c, adp=adp_c),
    As4Choice(precursor=precursor, factor=free, bound=bound, included=minus, skipped=plus),
    *(part for name, (rna, loaded, message, inactive) in targets.items() for part in (
        shared.splice.export.HostDelivery(nuclear=rna, receptor=shared.splice.export.tap.pair,
                                          loaded=loaded, message=message).named("nrxn1_export_" + name),
        tr.MessageDecay(message=message, inactive=inactive).named("nrxn1_decay_" + name),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, docked, marked, precursor, bound)}
start.update({s: 0 * U for pools in targets.values() for s in pools})
