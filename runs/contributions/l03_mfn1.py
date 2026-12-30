"""Q8IWA4 RHEA:19669 PMIDs 27920125, 28114303. Select outer
membrane MFN1 isoform 1. Chen et al. 2003 doi:10.1083/jcb.200211046
supports homo- and heterotypic mitofusin complexes in mouse cells.
Approximate both as reversible contacts with GTP hydrolysis upon
release. No claim that each contact yields fusion.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l03_mfn2 as m, l03_pink1_ub as ub
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MixedContact(Component):
    source = (
        "Assume random apposition with both orientations for unlike "
        "pairs, giving twice the identical pair coefficient. Borrow "
        "MFN2 unit GTP midpoint and 1 T residence."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    _fraction = gtp / (1 * U + gtp)
    dock = cycle(rate=binding * first * second * _fraction * _fraction,
                 per_cycle=[spend(1, first), spend(1, second), spend(2, gtp), form(1, pair)])
    release = cycle(rate=turnover * pair,
                    per_cycle=[spend(1, pair), form(1, first), form(1, second),
                               form(2, gdp), form(2, pi)], publish_extent=True)


active = cell.stock(cytosol, "outer_membrane_mfn1", U)
paired = cell.stock(cytosol, "mfn1_trans_pair_two_gtp", U)
mixed = cell.stock(cytosol, "mfn1_mfn2_trans_pair_two_gtp", U)
# PMID 21615408 supports MFN1 as a Parkin substrate. Borrow the
# existing free MFN2 tagging scale without assuming a measured ratio.
homotypic = m.MitofusinContact(free=active, pair=paired, gtp=m.gtp, gdp=m.gdp, pi=m.phosphate_c,
                               ligase=ub.parkin_p, charged=ub.charged, idle=ub.idle,
                               seed=ub.seed).named("mfn1_contacts")
heterotypic = MixedContact(first=active, second=m.active, pair=mixed,
                           gtp=m.gtp, gdp=m.gdp, pi=m.phosphate_c)
parts: tuple[Component, ...] = (
    homotypic, heterotypic, Access(pool=active).named("mfn1_access"),
    synthesis(active, 0.05 * U / T, source="Assume maintenance at unit free MFN1."),
    degradation(active, 0.05 / T, source="Borrow free MFN2 lifetime of 20 T."),
)
# At fixed MFN2 input vary MFN1. Count two copies in homotypic
# contacts and one per mixed contact when comparing tag availability.
start: dict[Stock, Quantity] = {active: 1 * U, paired: 0 * U, mixed: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_mfn1 = measured_lifetime("MFN1", active)
parts = life_mfn1.renew(parts)
start.update(life_mfn1.start)
