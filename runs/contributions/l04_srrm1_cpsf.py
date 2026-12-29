"""PMID 11739730. Human SRm160 associates with CPSF and promotes
cleavage more effectively on splicing-active substrates in vitro.
Test this on the U2-containing FOS cohort. Assume one SRRM1 set
binds a complete CPA particle with resident CPSF160, without
inferring direct contact or a requirement for SRRM2.
Compare splicing-dependent DHX16 delivery and FOS tail formation
at matched coactivator supply with and without FOS. Held contains
one coactivator and all components of fos.assembled. Return the
set at cleavage, generating one downstream fragment as usual.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l04_fos_cpsf3 as fos, l04_srrm1 as sr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class AssistedFosCut(Component):
    source = "Assume twofold acceleration over 1/T basal CPSF73 on occupied substrate. Water buffered."
    bound: Stock = reads_amount(U)
    cut: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    activity = parameter(2 / T, nonnegative=True)
    cleave = cycle(rate=activity * bound,
                   per_cycle=[move(1, bound, cut), form(1, fragment), form(1, factor)],
                   publish_extent=True)


held = cell.stock(nucleus, "fos_core_cpa_srrm1", U)
parts: tuple[Component, ...] = (
    Access(pool=sr.free).named("srrm1_sets_access"),
    Access(pool=held, ceiling=4 / T).named("srrm1_cpa_access"),
    # Match SRRM1 splice capture 2/(U T), assume CPA 2 T residence.
    CapPartner(cap=fos.assembled, partner=sr.free, occupied=held).named("srrm1_cpa_capture"),
    AssistedFosCut(bound=held, cut=fos.cleaved, fragment=fos.fragment, factor=sr.free),
)
start: dict[Stock, Quantity] = {held: 0 * U}
