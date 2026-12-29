"""From ERRalpha-responsive PERM1 supply to muscle mitochondrial contacts.

Q5SV97. PMID 23836911 supports PGC-1alpha/ERRalpha occupancy at the
mouse Perm1 locus. PMID 34385433 reports PERM1 association with
MICOS-MIB and ankyrin B and altered subsarcolemmal localization in
mouse muscle. Transfer these interactions to an optional human muscle
pulse. Do not assign a direct effect on respiratory activity.

Compare SIRT3 transcript output and TOMM40 insertion when accessible
PERM1 loci vary. Count each bound locus toward both nuclear factors.
Both new contact states retain PERM1 and an intact MIB including one
SAM unit. Only the final state holds a sarcolemmal ankyrin B site.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_esrra import ErrInduction, product, receptor
from runs.contributions.l03_mib import curved
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.contributions.l03_perm1 import bound
from runs.contributions.l03_perm1 import engaged
from runs.contributions.l03_perm1 import inactive
from runs.contributions.l03_perm1 import message
from runs.contributions.l03_perm1 import precursor


class MuscleInduction(ErrInduction):
    source = (
        "Borrow ESRRA joint occupancy and expression rates. Use the "
        "1 T precursor transition for outer membrane targeting instead "
        "of matrix import. Ignore replacement during the pulse."
    )


class SarcolemmalContact(Component):
    source = (
        "Assume one accessible PERM1 per MIB, then one ankyrin B "
        "site. Borrow 1 T unit capture and 4 T residence. Model the "
        "limiting case of reversal before SAM release."
    )
    site: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    tether = cycle(rate=bind * site * partner,
                   per_cycle=[move(1, site, occupied), spend(1, partner)])
    release = cycle(rate=off * occupied, per_cycle=[move(1, occupied, site), form(1, partner)])


locus = cell.stock(nucleus, "perm1_response_sites", U)
perm1, pair, ank, tether = states = tuple(
    cell.stock(cytosol, name, U) for name in ("outer_membrane_perm1", "mib_perm1", "sarcolemmal_ank2", "mib_perm1_ank2")
)
parts: tuple[Component, ...] = (
    MuscleInduction(factor=receptor, coactivator=product, locus=locus, bound=bound,
                    message=message, precursor=precursor, imported=perm1).named("perm1_muscleinduction"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_perm1"),
    tr.MessageDecay(message=message, inactive=inactive).named("perm1_decay"),
    Access(pool=curved).named("mib_contact_access"),
    Access(pool=pair).named("mib_perm1_access"),
    SarcolemmalContact(site=curved, partner=perm1, occupied=pair).named("mib_perm1"),
    SarcolemmalContact(site=pair, partner=ank, occupied=tether).named("perm1_ank2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (locus, *states)}
