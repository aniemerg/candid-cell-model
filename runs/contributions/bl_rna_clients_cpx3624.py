"""NCBP2-dependent transfer of capped RNA and canonical CBC to TREX, releasing NCBP3.

Human Complex Portal CPX-3624 contains one NCBP1 and one NCBP3. The original alternative
cap-binding proposal is described in PMID 26382858. Human work in DOI
10.1038/s41467-018-04142-7 and DOI 10.1093/nar/gkaa744 supports compatibility with
NCBP2, weak cap recognition by the isolated alternative pair, and association of NCBP3
with EJC and TREX. Do not assign the isolated pair the same cap function as canonical
NCBP1-NCBP2.

Assume NCBP2 joins the pair before RNA binding.

Draw from the same Am-first cap cohort as PCIF1 and canonical cap capture. Use the same
eligible fraction as TREX capture (Reactome R-HSA-8849157). Junction status is an RNA
attribute. No second junction reader is withdrawn. Assume NCBP3 leaves on TREX
recruitment. The cap retains NCBP1 and NCBP2 through this transition. TAP loading and
pore passage remain downstream.

Count NCBP1, NCBP2 and NCBP3 once each in every new intermediate, and one RNA in cargo.
After transfer include the newly assembled canonical complex in the CBC total, alongside
the original CBC assembly extent. Free NCBP2 now competes between two assembly routes.
No cap specificity is inferred.

Each new intermediate starts empty. Existing protein, RNA and cofactor inputs retain
their original owners. Amounts U and times T are illustrative. Assume mass action with
the chosen encounter and handoff hazards at unit partners, and first-order escape. Rates
and encounter order are unmeasured. Access apportions simultaneous withdrawals subject
to its existing 2/T ceiling.
"""
from cellmodel import Component, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import bl_cpx_3624 as core, l04_cbc as cbc
from runs.contributions import l04_pcif1 as cap, l04_trex_loading as trex
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class AccessoryRecruitment(Component):
    source = 'Human NCBP3 compatibility with NCBP1-NCBP2, DOI 10.1038/s41467-018-04142-7.'
    pair: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=(association * pair * small),
        per_cycle=[
            spend(1, pair), spend(1, small), form(1, assembled),
        ],
        publish_extent=True,
    )
    release = parameter(1 / T, nonnegative=True)
    escape = cycle(
        rate=release * assembled,
        per_cycle=[
            spend(1, assembled), form(1, pair), form(1, small),
        ],
    )


class AccessoryCapCapture(Component):
    source = 'Require NCBP2 at cap capture. Assume one capped RNA per three-chain unit.'
    assembled: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=(association * assembled * rna),
        per_cycle=[
            spend(1, assembled), spend(1, rna), form(1, occupied),
        ],
        publish_extent=True,
    )
    release = parameter(1 / T, nonnegative=True)
    escape = cycle(
        rate=release * occupied,
        per_cycle=[
            spend(1, occupied), form(1, assembled), form(1, rna),
        ],
    )


class AccessoryTrexHandoff(Component):
    source = 'DOI 10.1093/nar/gkaa744. Assume TREX engagement releases NCBP3 but retains canonical CBC.'
    occupied: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    accessory: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=(trex.recruitment.eligible * association * occupied * scaffold),
        per_cycle=[
            spend(1, occupied), spend(1, scaffold), form(1, loaded), form(1, accessory),
        ],
        publish_extent=True,
    )


trimer = cell.stock(nucleus, "rna_client_3624_trimer", U)
cargo = cell.stock(nucleus, "rna_client_3624_cargo", U)
parts = (
    Access(pool=core.pair).named("rna_client_3624_alternative_access"),
    Access(pool=cbc.cbp20).named("rna_client_3624_small_access"),
    AccessoryRecruitment(
        pair=core.pair, small=cbc.cbp20, assembled=trimer,
    ).named("rna_client_3624_recruit"),
    AccessoryCapCapture(
        assembled=trimer, rna=cap.am, occupied=cargo,
    ).named("rna_client_3624_capture"),
    AccessoryTrexHandoff(
        occupied=cargo, scaffold=trex.free, loaded=trex.bound, accessory=core.right,
    ).named("rna_client_3624_handoff"),
    Access(pool=trimer).named("rna_client_3624_trimer_access"),
    Access(pool=cargo).named("rna_client_3624_cargo_access"),
)
start = {
    trimer: 0 * U,
    cargo: 0 * U,
}
