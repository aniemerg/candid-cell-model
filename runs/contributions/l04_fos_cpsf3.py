"""Resolve the distal-site cohort of TOX3-dependent FOS.

R-HSA-9970141 models core CPA recruitment to a capped A complex.
Pool prior capping and early spliceosome assembly into formation
of a CBC and U2-bearing precursor. Use one assembled CPSF unit,
one CPSF6-containing CFIm and one CstF hexamer per CPA. Other splice
factors are buffered. Resolve post-tail recycling per R-HSA-9970428.
Pool subsequent splice completion and CBC dissociation into export
competence. Assume rapid core ubiquitin reset and PP1 exchange. Include each reserved factor in its total.

R-HSA-9970193. Human RBBP6 data (PMC4201286) support efficient
processing of AU-rich FOS RNA. Depletion increased distal usage
genome-wide, so do not infer that RBBP6 favors distal over proximal
selection. Treat full-length transcripts as eligible at the distal
site. Assume Zn-loaded CPSF3 and buffered water. Reuse PAPOLA and
PABPN1. Count free precursor, all three complexes, cut, primed and mature
RNA before the existing export. Each cleavage yields one fragment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_cpsf6 as processing, l04_paxt as paxt, l04_tox3 as locus
from runs.contributions import l04_u2af as splice, l09_srrt as cap
from runs.contributions import l05_dtd1 as products, l10_exchange as energy
from runs.contributions.l04_cfiim import dimer
from runs.contributions.l04_core_cpa import core
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class DistalCleavage(Component):
    source = (
        "R-HSA-9970179, PMID 35177537. Assume one transient PAPOLA and "
        "one RBBP6 per CF II encounter. Treat PP1 contacts as permissive. "
        "ATP binding promotes assembly without consumption until tailing. "
        "Assume 1 T assembly at unit partners except 0.1 U CF II, 1 T "
        "cleavage, 2 T accessory residence and 2/T shared exit limits."
    )
    complex_pool: Stock = reads_amount(U)
    cfii: Stock = reads_amount(U)
    cbc: Stock = reads_amount(U)
    u2: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    pap: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    primer: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    tailed: Stock = reads_amount(U)
    pabpn1: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    recognition = parameter(1 / (U * U * T), nonnegative=True)
    # Assume one T for CF II recruitment at 0.1 U dimer.
    binding = parameter(20 / (U * U * U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    recognize = cycle(
        rate=recognition * precursor * cbc * u2,
        per_cycle=[move(1, precursor, early), spend(1, cbc), spend(1, u2)],
    )
    association = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(
        rate=association * early * complex_pool,
        per_cycle=[move(1, early, partial), spend(1, complex_pool)],
        publish_extent=True,
    )
    stabilize = cycle(
        rate=binding * partial * cfii * pap * factor * atp / (1 * U + atp),
        per_cycle=[move(1, partial, assembled), spend(1, cfii), spend(1, factor), spend(1, pap)],
    )
    detach = cycle(
        rate=dissociation * assembled,
        per_cycle=[move(1, assembled, partial), form(1, cfii), form(1, factor), form(1, pap)],
    )
    cut = cycle(
        rate=activity * assembled,
        per_cycle=[move(1, assembled, cleaved), form(1, fragment)], publish_extent=True,
    )
    # Bound PAPOLA is already included in every post-cleavage unit.
    # Borrow the 10 + 240 residue tail from l04_cpsf6. Assume 1 T per
    # stage at unit ATP or PABPN1 and one PABPN1 complement per tail.
    addition = parameter(1 / (U * T), nonnegative=True)
    recycling = parameter(1 / T, nonnegative=True)
    prime = cycle(rate=addition * cleaved * atp,
                  per_cycle=[move(1, cleaved, primer), spend(10, atp), form(10, ppi)])
    coat = cycle(rate=association * primer * pabpn1,
                 per_cycle=[move(1, primer, coated), spend(1, pabpn1)])
    extend = cycle(rate=addition * coated * atp,
                   per_cycle=[move(1, coated, tailed), spend(240, atp), form(240, ppi)])
    release = cycle(
        rate=recycling * tailed,
        per_cycle=[move(1, tailed, ready), form(1, complex_pool), form(1, factor),
                   form(1, pap), form(1, cfii), form(1, cbc), form(1, u2), form(1, pabpn1)],
        publish_extent=True,
    )


rbbp6 = cell.stock(nucleus, "available_full_length_rbbp6", U)
early = cell.stock(nucleus, "fos_capped_a_complex", U)
partial = cell.stock(nucleus, "fos_cpa_before_cfii", U)
assembled = cell.stock(nucleus, "fos_core_cpa_a_complex", U)
cleaved = cell.stock(nucleus, "fos_distal_cut", U)
fragment = cell.stock(nucleus, "fos_downstream_fragment", U)
primer = cell.stock(nucleus, "fos_distal_a10", U)
coated = cell.stock(nucleus, "fos_distal_a10_pabpn1", U)
tailed = cell.stock(nucleus, "fos_distal_a250_cpa", U)
ready = cell.stock(nucleus, "fos_distal_polyadenylated", U)
parts: tuple[Component, ...] = (
    Access(pool=assembled).named("fos_complete_cpa_access"),
    Access(pool=processing.papola).named("free_papola_access"),
    DistalCleavage(pap=processing.papola, atp=energy.atp_c, complex_pool=core, factor=rbbp6, precursor=locus.rna,
                   cbc=cap.free, u2=splice.free_u2, early=early, partial=partial, assembled=assembled,
                   cfii=dimer, cleaved=cleaved, fragment=fragment, primer=primer, coated=coated,
                   tailed=tailed, pabpn1=paxt.pabpn1, ppi=products.ppi, ready=ready),
    Access(pool=paxt.pabpn1).named("free_pabpn1_access"),
)
start: dict[Stock, Quantity] = {
    partial: 0 * U, rbbp6: 1 * U, early: 0 * U, assembled: 0 * U, cleaved: 0 * U,
    coated: 0 * U, tailed: 0 * U, fragment: 0 * U, primer: 0 * U, ready: 0 * U,
}
