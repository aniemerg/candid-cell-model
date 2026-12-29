"""Q8IYK4 PMID 19075007. Resolve one accessible hydroxylysine
on ER alpha1(IV) before alpha112 assembly. Apply collagen IV
activity to this chain as a conditional coexpression comparison.
Neither COLGALT isoform requires the other. Select chains with
an open modification window. Allow exit without either sugar,
or glucose addition by LH3 after galactosylation. Other sites
and differing secretion efficiencies remain unresolved.

Replace prepared alpha1 by Hyl at equal alpha2. Vary COLGALT2
and compare shared LH3 donor occupancy, alpha5 modification and
alpha112 export. Count two alpha1 per trimer and a UDP for each
sugar transfer including donor recycling. Follow modifications
by extent after merging into the common mature chain state.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_col4a1 import a1
from runs.contributions.l02_col10_glycan import CollagenCapture
from runs.contributions.l02_col6_glycan import (
    TypeSixGlycanCompletion, first, second, galactose, udp, loaded, spent,
)
from runs.contributions.l03_collagen_iv import collagen


class AlphaOneGlycan(TypeSixGlycanCompletion):
    source = "Borrow type VI site access and unit LH3 transfer. Match alpha5 2 T Hyl exit."
    escape = parameter(0.5 / T, nonnegative=True)
    close = flow(source=TypeSixGlycanCompletion.site, target=TypeSixGlycanCompletion.ready,
                 rate=escape * TypeSixGlycanCompletion.site, publish_total=True)


hyl = collagen("er_alpha1_hyl")
gal_hyl = collagen("er_alpha1_gal_hyl")
# PMID 19075007. Transfer the type X encounter and escape rates
# with the isoform-specific apparent UDP-Gal midpoints. Count one
# alpha1 and one enzyme while held, including after UDP release.
bound1, post1, bound2, post2 = complexes = tuple(
    collagen("er_alpha1_" + label)
    for label in ("hyl_colgalt1", "gal_hyl_colgalt1", "hyl_colgalt2", "gal_hyl_colgalt2")
)
shared = dict(site=hyl, donor=galactose, product=gal_hyl, udp=udp)
parts: tuple[Component, ...] = (
    CollagenCapture(free=first, held=bound1, modified=post1, **shared).named("col4a1_colgalt1"),
    CollagenCapture(free=second, held=bound2, modified=post2, half=(33.5 / 20) * U,
                    **shared).named("col4a1_colgalt2"),
    AlphaOneGlycan(site=hyl, intermediate=gal_hyl, ready=a1, loaded=loaded, spent=spent),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (hyl, gal_hyl, *complexes)}
