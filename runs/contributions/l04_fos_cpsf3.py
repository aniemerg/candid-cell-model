"""Resolve an assumed distal-site cohort of TOX3-dependent FOS.

R-HSA-9970193. Human RBBP6 data (PMC4201286) support efficient
processing of AU-rich FOS RNA. Depletion increased distal usage
genome-wide, so do not infer that RBBP6 favors distal over proximal
selection. Treat these full-length transcripts as already eligible
at the distal site. One cleavage before polyadenylation, one downstream
fragment per event. Assume Zn-loaded CPSF3, water and other machinery
permissive. Reuse PAPOLA and the same PABPN1-assisted extension.
Count precursor, cut, primed and mature RNA before the existing export.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l04_cpsf6 as processing, l04_paxt as paxt, l04_tox3 as locus
from runs.contributions import l05_dtd1 as products, l10_exchange as energy
from runs.nuclear_inventory import cell, nucleus


class DistalCleavage(Component):
    source = (
        "Assume saturable recruitment by full-length RBBP6 with half "
        "effect at 1 U and 1 T processing at unit partners, like basal CPSF3."
    )
    enzyme: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    cut = cycle(
        rate=activity * enzyme * precursor * factor / (factor + 1 * U),
        per_cycle=[move(1, precursor, cleaved), form(1, fragment)], publish_extent=True,
    )


rbbp6 = cell.stock(nucleus, "available_full_length_rbbp6", U)
cleaved = cell.stock(nucleus, "fos_distal_cut", U)
fragment = cell.stock(nucleus, "fos_downstream_fragment", U)
primer = cell.stock(nucleus, "fos_distal_a10", U)
ready = cell.stock(nucleus, "fos_distal_polyadenylated", U)
parts: tuple[Component, ...] = (
    DistalCleavage(enzyme=processing.enzyme, factor=rbbp6, precursor=locus.rna,
                   cleaved=cleaved, fragment=fragment),
    processing.NuclearPolyadenylation(enzyme=processing.papola, cut=cleaved, primed=primer,
                                    ready=ready, binder=paxt.pabpn1, atp=energy.atp_c,
                                    ppi=products.ppi).named("fos_papola"),
)
start: dict[Stock, Quantity] = {
    rbbp6: 1 * U, cleaved: 0 * U, fragment: 0 * U, primer: 0 * U, ready: 0 * U,
}
