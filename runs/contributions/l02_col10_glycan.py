"""Resolve capture, transfer and product release on procollagen X.

R-HSA-8948231 separates release from sugar transfer. A product-bound
complex still holds one COLGALT and one substrate equivalent after UDP
release. Only dissociation frees enzyme for type IV or VI and exposes
the new Gal-Hyl to LH3. Assume a 0.5 T post-transfer residence.

R-HSA-8948228, PMIDs 19075007 and 20470363. COLGALT1 and COLGALT2
are alternatives. Select a site destined for both transfers, based
on porcine growth plate collagen X (Matrix Biology 1999, PII
S0945053X99000153). A trimer equivalent carries one tracked Hyl.
Follow this subset to completion rather than imposing glycosylation
on all chains entering the independent folded COL10A1 pool.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l02_col10a1 import folded
from runs.contributions.l02_plod1 import hyl as type_i, intermediate as type_i_gal
from runs.contributions.l09_turnover import Access
from runs.contributions.l02_colgalt1 import active as first
from runs.contributions.l02_colgalt2 import active as second
from runs.contributions.l02_uggt2 import udp
from runs.contributions.l02_lh3_donor import loaded, spent
from runs.contributions.l05_ugt8 import donor as galactose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CollagenCapture(Component):
    source = (
        "Use free enzyme as in ER type IV transfer. Assume encounter "
        "before productive donor use and 2 T dissociation lifetime. "
        "Apply COLGALT1 and COLGALT2 apparent UDP-Gal midpoints of "
        "18.7 and 33.5 micromolar at 20 micromolar/U as effective "
        "transfer responses, not binding constants. Allocate free "
        "enzyme for binding and turnover. Metals and protons buffered."
    )
    free: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    dissociation = parameter(2 / T, nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    half = parameter((18.7 / 20) * U, within=(0.001, 1000))
    limit = parameter(2 / T, nonnegative=True)
    held_access = share(held, capacity=limit * held, grant=proportional)
    bind = cycle(rate=capture * free * site,
                 per_cycle=[move(1, site, held), spend(1, free)])
    detach = cycle(rate=release * held, per_cycle=[move(1, held, site), form(1, free)])
    add = cycle(rate=transfer * held * donor / (half + donor),
                per_cycle=[move(1, held, modified), move(1, donor, udp)],
                publish_extent=True)
    separate = cycle(rate=dissociation * modified,
                     per_cycle=[move(1, modified, product), form(1, free)], publish_extent=True)


class TypeXCompletion(Component):
    source = (
        "R-HSA-8948222 motivates Gal-Hyl dissociation. Use reversible "
        "acceptor binding for the supported glucose transfer (PMID 10934207), "
        "without assigning disputed galactosylation to LH3. Assume donor "
        "first and one occupied dimer per site. Assume 1/(U T) capture, "
        "1/T off and 2/T transfer. R-HSA-8948224 separates product "
        "release (assume 2/T) from catalysis and subsequent UDP unloading. Keep "
        "both unit demands for the earlier Hyl site. Lump remaining "
        "folding into completion for the doubly modified cohort."
    )
    loaded: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    modified_site: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(site, capacity=limit * site, grant=proportional)
    engaged_access = share(engaged, capacity=limit * engaged, grant=proportional)
    off = parameter(1 / T, nonnegative=True)
    transfer = parameter(2 / T, nonnegative=True)
    capture = cycle(rate=activity * loaded * intermediate,
                    per_cycle=[move(1, intermediate, engaged), spend(1, loaded)])
    release = cycle(rate=off * engaged,
                    per_cycle=[move(1, engaged, intermediate), form(1, loaded)])
    release_product = parameter(2 / T, nonnegative=True)
    add = cycle(rate=transfer * engaged, per_cycle=[move(1, engaged, modified_site)])
    complete = cycle(rate=release_product * modified_site,
                     per_cycle=[move(1, modified_site, product), form(1, spent)],
                     publish_extent=True)


site, bound1, bound2, intermediate, post1, post2, engaged, post3 = (
    cell.stock(cytosol, "er_col10a1_" + label, U)
    for label in ("hyl", "hyl_colgalt1", "hyl_colgalt2", "gal_hyl",
                  "gal_hyl_colgalt1", "gal_hyl_colgalt2", "gal_hyl_lh3_udp_glc",
                  "glc_gal_hyl_lh3_udp")
)
# PMID 19075007 recombinant GLT25D2 collagen galactosylation.
# In a coexpressing context select one exposed alpha1(I) helical
# Hyl per early trimer. This assignment is illustrative. Preserve
# the PLOD1 folding escape and PLOD3 glucose transfer after release.
bound_i = cell.stock(cytosol, "er_col1a1_hyl_colgalt2", U)
post_i = cell.stock(cytosol, "er_col1a1_gal_hyl_colgalt2", U)
shared = dict(site=site, donor=galactose, udp=udp, product=intermediate)
parts: tuple[Component, ...] = (
    Access(pool=first).named("er_colgalt1_free"),
    Access(pool=second).named("er_colgalt2_free"),
    CollagenCapture(free=second, held=bound_i, modified=post_i, half=(33.5 / 20) * U,
                    site=type_i, donor=galactose, udp=udp, product=type_i_gal).named("col1a1_colgalt2"),
    CollagenCapture(free=first, held=bound1, modified=post1, **shared).named("col10a1_colgalt1"),
    CollagenCapture(free=second, held=bound2, modified=post2, half=(33.5 / 20) * U, **shared).named("col10a1_colgalt2"),
    TypeXCompletion(loaded=loaded, site=site, intermediate=intermediate, product=folded,
                    engaged=engaged, modified_site=post3, spent=spent),
)
# At fixed type X Hyl vary coexpressed COLGALT2 and compare free
# COLGALT1 for type IV and X arrival in cartilage. Include each held
# state in both enzyme and trimer totals. Two UDP per completion from Hyl.
start: dict[Stock, Quantity] = {s: 0 * U for s in (bound_i, post_i, site, bound1, bound2, intermediate, post1, post2, engaged, post3)}
