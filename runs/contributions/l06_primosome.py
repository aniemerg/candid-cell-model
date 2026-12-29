"""A limited cycling-state pulse, tracking one adenylate of each type.

Supply available initiation sites and a small shared dATP cohort. Compare
different primosome abundance and follow l02_rrm1 feedback. Count sites
as available, occupied, RNA-bearing or handed off. Count each RNA-bearing
or handed-off site as one traced AMP and each handoff as one traced dAMP.
Other residues are implicit. These are partial demands, not the cost of
an entire primer or a prediction of genome replication.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_rrm1 import datp
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.nuclear_inventory import cell, nucleus


class Primosome(Component):
    source = (
        "CPX-2087 Identifiers and Description, PMID 26975377 human "
        "primosome structures and activity measurements. A single assembled "
        "complex remains occupied across RNA synthesis and transfer to "
        "Pol alpha. One internal ATP incorporation followed by one dATP "
        "incorporation represents the traced subset only. Nuclear nucleotide "
        "exchange and PPi export assumed fast. No template sequence modeled."
    )
    available: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    handed: Stock = reads_amount(U)
    ribo: Stock = reads_amount(U)
    deoxy: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    initiation = parameter(1 / (U * T), nonnegative=True)
    extension = parameter(1 / (U * T), nonnegative=True)
    occupy = cycle(
        rate=capture * available * site,
        per_cycle=[spend(1, available), move(1, site, bound)], publish_extent=True,
    )
    prime = cycle(
        rate=initiation * bound * ribo,
        per_cycle=[move(1, bound, primed), move(1, ribo, released)], publish_extent=True,
    )
    handoff = cycle(
        rate=extension * primed * deoxy,
        per_cycle=[move(1, primed, handed), form(1, available), move(1, deoxy, released)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "free_pol_alpha_primase", U)
site = cell.stock(nucleus, "available_priming_sites", U)
bound = cell.stock(nucleus, "occupied_priming_sites", U)
primed = cell.stock(nucleus, "rna_primed_sites", U)
handed = cell.stock(nucleus, "hybrid_primers_handed_off", U)
reaction = Primosome(available=active, site=site, bound=bound, primed=primed, handed=handed,
                      ribo=atp_c, deoxy=datp, released=ppi)
# Correct handoff here and the 2-oxo-dATP misincorporation in
# l05b_nudt1_oxo_datp both draw on the RNA-primed sites, so this pool
# needs one policy, kept with its owner.
parts: tuple[Component, ...] = (reaction, Access(pool=primed).named("rna_primed_site_access"))
# Closed preassembled enzyme sets over a short pulse. Assume capture twice
# as fast as each subsequent step at unit inputs. No cycling sites initially.
start: dict[Stock, Quantity] = {
    active: 0.1 * U, site: 0 * U, bound: 0 * U, primed: 0 * U, handed: 0 * U,
}
