"""Conditional SRCAP assembly draws YEATS4 away from its free reader pool.

R03 Q9UEE9 GO:0000812 IBA 840284 is indirect. Human biochemical and
pluripotent-cell work (PMCID PMC12636367) supports CFDP1-dependent H2A.Z
deposition. PMCID PMC13426437, human SRCAP structural intermediates, informs
a single dimer swap. Test a finite nuclear CFDP1 pulse. Follow both YEATS4
recruitment and the remaining canonical H2A available to PRC1.

Assume one H2AK119 handle represents one nucleosomal canonical dimer.
Exchange only unmodified canonical sites. Count H2A + H2Aub + deposited Z
as total sites. The displaced dimer is retained separately. No prediction
of accessibility at any gene. Assume nucleocytosolic nucleotide equilibration.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.acetylation import yeats4_free
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, h2a, nucleus


class SRCAPAssembly(Component):
    source = (
        "Assume a preformed SRCAP remainder binds one GAS41/YEATS4 and one "
        "CFDP1. Lump assembly order and transient subunit release into a "
        "reversible active population. Closed subunit cohort over one pulse, "
        "no replacement. Assume unit assembly hazard and mean residence 2 T."
    )
    reader: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    capacity = parameter(2 / T, nonnegative=True)
    sharing = share(reader, capacity=capacity * reader, grant=proportional)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * reader * factor * remainder,
        per_cycle=[spend(1, reader), spend(1, factor), spend(1, remainder), form(1, active)],
    )
    unbind = cycle(
        rate=release * active,
        per_cycle=[spend(1, active), form(1, reader), form(1, factor), form(1, remainder)],
    )


class SRCAPExchange(Component):
    source = (
        "Assume one ATP equivalent per productive swap, a lower-complexity "
        "cost with futile steps omitted. At unit enzyme, donor and ATP choose "
        "0.1/T encounter rate per unmodified site. Synthetic kinetics."
    )
    active: Stock = reads_amount(U)
    canonical: Stock = reads_amount(U)
    variant: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    deposited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * U * T), nonnegative=True)
    exchange = cycle(
        rate=activity * active * canonical * variant * atp,
        per_cycle=[spend(1, canonical), spend(1, variant), form(1, displaced), form(1, deposited),
                   spend(1, atp), form(1, adp), form(1, pi)],
        publish_extent=True,
    )


cfdp1, remainder, active, variant, displaced, deposited = (
    cell.stock(nucleus, name, U) for name in (
        "free_cfdp1", "srcap_remainder", "active_srcap", "free_h2az_h2b",
        "evicted_h2a_h2b", "deposited_h2az_h2b",
    )
)
assembly = SRCAPAssembly(reader=yeats4_free, factor=cfdp1, remainder=remainder, active=active)
remodel = SRCAPExchange(
    active=active, canonical=h2a, variant=variant, displaced=displaced, deposited=deposited,
    atp=atp_c, adp=adp_c, pi=phosphate_c,
)
parts: tuple[Component, ...] = (assembly, remodel)
# One donor and one remainder equivalent. No CFDP1 pulse or prior exchange by default.
start: dict[Stock, Quantity] = {
    cfdp1: 0 * U, remainder: 1 * U, active: 0 * U, variant: 1 * U, displaced: 0 * U, deposited: 0 * U,
}
