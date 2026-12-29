"""PKA-sensitive spinophilin occupancy links actin and PP1 supply.

Q96SB3, PMID 19151759 supports an actin scaffold at protrusions.
PMIDs 12417592 and 16300646 support PKA-dependent loss of actin
binding and PP1 contribution to Ser94 reset in neuronal systems.
Select an accessible neuronal pulse. Represent Ser94 only and use
PPP1CA and PRKACA as catalytic family representatives.

Compare F-actin availability and SHOC2 assembly across cAMP pulses.
One ACTB footprint persists through PP1 recruitment. Only the final
contact retains PPP1CA. One ATP phosphate per marked adaptor returns
to phosphate on reset. No filopodium geometry inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.destinations import filament
from runs.contributions.l01_fscn1 import FascinMark
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l03_pkig import active
from runs.contributions.l07_shoc2 import ppp1ca
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpineContact(TransContact):
    source = "Assume actin before PP1, 1/(U T) capture and 2 T residence for both."


class SpineMark(FascinMark):
    source = "Borrow fascin 1/(U² T) effective single transfer. Exclude marked adaptor from actin."


class SpineReset(Component):
    source = "Assume mobile PPP1CA alone resets free adaptor in 1 T at unit input. Buffer water."
    kinase_target: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    reset = cycle(rate=activity * enzyme * kinase_target,
                  per_cycle=[move(1, kinase_target, restored), form(1, pi)], publish_extent=True)


free, marked, bound, local = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mobile_ppp1r9b", "ppp1r9b_ps94", "actb_ppp1r9b", "actb_ppp1r9b_ppp1ca",
))
parts: tuple[Component, ...] = (
    SpineContact(receptor=free, sites=filament, occupied=bound).named("spinophilin_actb"),
    SpineContact(receptor=bound, sites=ppp1ca, occupied=local).named("spinophilin_pp1"),
    SpineMark(kinase=active, free=free, marked=marked, atp=atp_c, adp=adp_c),
    SpineReset(kinase_target=marked, enzyme=ppp1ca, restored=free, pi=phosphate_c),
    Access(pool=free).named("spinophilin_access"),
    Access(pool=bound).named("actb_spinophilin_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
