"""PMID 26321642 MITRAC membership, PMC4793088 human fibroblast
COX1 assembly intermediates with residual assembly in SURF1 deficiency.
Assume SURF1 accelerates maturation after CuB delivery on this branch.
COA3 remains in the intermediate. No direct COA3 binding or specific
heme transfer chemistry assigned. Each extra set reserves two heme A
equivalents upstream (l03_cox15), so no second debit here.

Q49B96 PMID 35750769 supports COX19-assisted COX11 copper
coordination in human cells. Borrow COX17 donation from purified yeast
proteins (PMID 15199057). Count transferable Cu(I) site equivalents
on COX11 without assigning oligomer size. Follow a CuB-resolved route
at the COX1:COX4 handoff. For exclusive tracking set the parallel
MitracHandoff.transfer to zero. Include one copper in each completed
module from this route and two in each SCO-dependent CuA completion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_ndufb10 import B10Oxidation, oxidized, reduced
from runs.contributions.l02_cox14 import paired, extra, first, free
from runs.contributions.l02_cox17 import loaded, two
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CuBRelay(Component):
    source = (
        "Assume 1 T encounters at unit pools. Resolve a COX19-held "
        "site, release on loading and return two-bridge apo COX17 "
        "without coupled oxidation. Buffer thiol maintenance. Timing "
        "relative to COX4 and COX5A is provisional."
    )
    escort: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    metalated: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    assisted: Stock = reads_amount(U)
    # Assume residual capture at one quarter of the assisted rate,
    # testing direction only. Permit escape if partner supply stalls.
    residual = parameter(0.25 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    encounter = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=encounter * escort * vacant,
                 per_cycle=[move(1, vacant, held), spend(1, escort)])
    load = cycle(rate=encounter * held * donor,
                 per_cycle=[move(1, donor, returned), move(1, held, holo), form(1, escort)])
    insert = cycle(rate=encounter * client * holo,
                   per_cycle=[move(1, client, metalated), move(1, holo, vacant)], publish_extent=True)
    recruit = cycle(rate=encounter * factor * metalated,
                    per_cycle=[move(1, metalated, assisted), spend(1, factor)])
    release = cycle(rate=escape * assisted,
                    per_cycle=[move(1, assisted, metalated), form(1, factor)])
    mature = cycle(rate=encounter * assisted * partners,
                   per_cycle=[move(1, assisted, module), spend(1, partners),
                              form(1, site), form(1, factor)], publish_extent=True)
    complete = cycle(rate=residual * metalated * partners,
                     per_cycle=[move(1, metalated, module), spend(1, partners), form(1, site)],
                     publish_extent=True)


escort, vacant, held, holo, metalated = states = tuple(cell.stock(matrix, name, U) for name in (
    "ims_cox19", "ims_cox11_site", "ims_cox19_cox11", "ims_cox11_cui", "mitrac_co1_cox4_cub",
))
surf = cell.stock(matrix, "mitrac_available_surf1", U)
assisted = cell.stock(matrix, "surf1_mitrac_co1_cox4_cub", U)
# PMID 23676665 Fig 1, HEK293 and HeLa oxidation half-time 8 min.
# Keep illustrative T independent of minutes. Assume permissive membrane
# potential and glutathione, two encounters as for NDUFB10. Count one
# CHCHD4 in each mixed intermediate, each resolution releases reduced relay.
incoming = cell.stock(cytosol, "new_reduced_cox19", U)
first_mix, one_ss, second_mix = intermediates = tuple(
    cell.stock(matrix, "ims_cox19_" + state, U)
    for state in ("chchd4_first", "one_ss", "chchd4_second")
)
parts: tuple[Component, ...] = (
    synthesis(incoming, 0 * U / T, source="Conditional cytosolic COX19 delivery."),
    B10Oxidation(client=incoming, ox=oxidized, mixed=first_mix, folded=one_ss,
                 red=reduced).named("cox19_first"),
    B10Oxidation(client=one_ss, ox=oxidized, mixed=second_mix, folded=escort,
                 red=reduced).named("cox19_second"),
    Access(pool=metalated).named("mitrac_cub_maturation"),
    Access(pool=assisted).named("surf1_mitrac_partition"),
    Access(pool=surf).named("surf1_free_access"),
    synthesis(surf, 0.05 * U / T, source="Assume balanced delivery for 1 U free SURF1."),
    degradation(surf, 0.05 / T, source="Borrow free MITRAC loss."),
    CuBRelay(factor=surf, assisted=assisted, escort=escort, vacant=vacant, held=held, donor=loaded, returned=two, holo=holo,
             client=paired, metalated=metalated, partners=extra, module=first, site=free),
    Access(pool=loaded).named("cox17_copper_partition"),
    Access(pool=paired).named("mitrac_cub_access"),
    synthesis(vacant, 0 * U / T, source="Optional mature COX11 site supply."),
    *(part for name, stock in (("cox19", escort), ("cox11", vacant)) for part in (
        Access(pool=stock).named(name + "_ims_access"),
        degradation(stock, 0.05 / T, source="Borrow free MITRAC 20 T lifetime."),
    )),
)
start: dict[Stock, Quantity] = {
    **{s: 0 * U for s in (*states, incoming, *intermediates, assisted)}, surf: 1 * U,
}
