"""An early type I procollagen cohort shares ER glycosylation with type IV.

Q02809 RHEA:16569, PMC4072593 supports LH1 action at helical type I
collagen lysines. Follow a representative accessible lysine per
trimer-equivalent before helix completion. Reuse the COLGALT1 and
LH3 enzyme pools for subsequent transfers, then merge all states
into FKBP65-assisted maturation. The helical site is distinct from
the later LOX telopeptide substrate. No requirement for modification
to permit secretion.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l02_colgalt1 import active as colgalt1
from runs.contributions.l02_fkbp10 import immature
from runs.contributions.l02_plod3 import Plod3Hydroxylation
from runs.contributions.l02_uggt2 import udp
from runs.contributions.l02_lh3_donor import loaded, spent
from runs.contributions.l03_bbox1 import gas, keto, succinate
from runs.contributions.l05_ugt8 import donor as galactose
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HelicalHydroxylation(Plod3Hydroxylation):
    source = (
        "Q02809. Assume iron-loaded LH1 and rapid oxygen and keto acid "
        "exchange. Borrow LH3 1 U half-response and 0.5/T unit hazard "
        "to compare ER demands without assuming measured affinities."
    )


class TypeOneSugars(Component):
    source = (
        "doi:10.1038/s41467-025-57768-9. Use l02_colgalt1 donor "
        "responses and 2 T mean escape at both steps. Share UDP-Gal "
        "and UDP-Glc through existing Golgi-independent ER allocations."
    )
    # PMID 19075007 human recombinant enzyme. Assume one accessible
    # alpha1(I) Hyl. Match type X capture, 2 T escape and 0.5 T
    # product release. Use 18.7 micromolar at 20 micromolar/U.
    bound: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    hyl: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    gal: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    half = parameter((18.7 / 20) * U, within=(0.001, 1000))
    capture = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(2 / T, nonnegative=True)
    galactosylation = parameter(1 / T, nonnegative=True)
    glucosylation = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    site_access = share(hyl, capacity=limit * hyl, grant=proportional)
    gal_access = share(intermediate, capacity=limit * intermediate, grant=proportional)
    bound_access = share(bound, capacity=limit * bound, grant=proportional)
    bind = cycle(rate=capture * first * hyl, per_cycle=[move(1, hyl, bound), spend(1, first)])
    detach = cycle(rate=escape * bound, per_cycle=[move(1, bound, hyl), form(1, first)])
    initiate = cycle(rate=galactosylation * bound * gal / (half + gal),
                     per_cycle=[move(1, bound, modified), move(1, gal, udp)], publish_extent=True)
    release = cycle(rate=dissociation * modified,
                    per_cycle=[move(1, modified, intermediate), form(1, first)])
    complete = cycle(rate=glucosylation * loaded * intermediate,
                     per_cycle=[move(1, intermediate, ready), move(1, loaded, spent)], publish_extent=True)
    skip = flow(source=hyl, target=ready, rate=escape * hyl)
    skip_second = flow(source=intermediate, target=ready, rate=escape * intermediate)


active = cell.stock(cytosol, "er_active_plod1", U)
early = cell.stock(cytosol, "procollagen_i_helical_lys", U)
hyl = cell.stock(cytosol, "procollagen_i_helical_hyl", U)
post = cell.stock(cytosol, "er_lh1_procollagen_i_hyl", U)
intermediate = cell.stock(cytosol, "procollagen_i_helical_gal_hyl", U)
route = HelicalHydroxylation(enzyme=active, substrate=early, ready=immature, hyl=hyl, post=post,
                            donor=keto, oxygen=oxygen, acid=succinate, gas=gas)
bound = cell.stock(cytosol, "er_col1a1_hyl_colgalt1", U)
modified = cell.stock(cytosol, "er_col1a1_gal_hyl_colgalt1", U)
sugars = TypeOneSugars(bound=bound, modified=modified, first=colgalt1, loaded=loaded, hyl=hyl, intermediate=intermediate,
                       ready=immature, gal=galactose, spent=spent, udp=udp)
# PMID 29449567 Data 2 row 6634 primary hepatocyte half-lives 21.593
# and 19.393 h are gene-level and lack a mapping to T for this cohort.
parts: tuple[Component, ...] = (
    route, sugars,
    synthesis(active, 0.05 * U / T, source="Assume balanced ER maturation at 1 U."),
    degradation(active, 0.05 / T, source="Match LH3 illustrative 20 T lifetime."),
)
# At fixed TENT5A-derived chain input vary LH1 and compare COPII
# capture and ER GalCer formation. Include early, post, hyl, bound, modified and intermediate
# in the chain balance and one UDP per sugar added, including LH3-bound
# UDP. In addition to both proline modifications each LH1 event consumes
# one oxygen and one 2-oxoglutarate and forms one succinate and one CO2.
start: dict[Stock, Quantity] = {bound: 0 * U, modified: 0 * U, active: 1 * U, post: 0 * U, early: 0 * U, hyl: 0 * U, intermediate: 0 * U}
