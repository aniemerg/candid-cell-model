"""Constitutive exit of inactive, pretagged SMO in a resting cilium.

At fixed ARL6 compare SSTR3 export and internal tagged SMO with varying
BBS1 in the BBIP1 assembly route. Count one tagged receptor throughout,
one BBSome and GTP-ARL6 per loaded coat. Keep activated SMO for GPR161
signaling separate from this pulse.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, reads_amount, spend
from runs.contributions import l01_arl6 as coat
from runs.contributions.l09_megf8 import marked
from runs.nuclear_inventory import cell


class SmoothenedExit(Component):
    source = (
        "Q8NFJ9 PMID 22228099 SMO association with BBS proteins. "
        "PMID 33185668 K63-dependent SMO exit from mammalian cilia. "
        "Assume permissive IFT and one already tagged client per "
        "BBS1-containing coat. Reuse SSTR3 binding and passage rates. "
        "Assume tag retained and equivalent to one MEGF8 sorting package "
        "for internalization without drawing another donor."
    )
    primed: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = cycle(rate=coat.route.loading * primed * cargo,
                    per_cycle=[move(1, cargo, loaded), spend(1, primed)])
    export = cycle(rate=coat.route.passage * loaded,
                   per_cycle=[move(1, loaded, outside), form(1, returned), form(1, inactive), form(1, pi)],
                   publish_extent=True)


cargo = cell.stock(coat.cilium, "inactive_k63_tagged_smo", U)
loaded = cell.stock(coat.cilium, "arl6_gtp_bbsome_tagged_smo", U)
parts: tuple[Component, ...] = (
    SmoothenedExit(primed=coat.primed, cargo=cargo, loaded=loaded, outside=marked,
                   returned=coat.waiting, inactive=coat.inactive, pi=coat.phosphate_c),
)
start: dict[Stock, Quantity] = {cargo: 0 * U, loaded: 0 * U}
