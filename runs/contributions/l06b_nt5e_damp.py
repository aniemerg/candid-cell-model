"""The dAMP arm of CD73, the one listed substrate l10_nt5e left out.

R-HSA-109278 states NT5E:Zn2+ hydrolyses AMP, dAMP, GMP and IMP.
l10_nt5e already runs AMP, GMP and IMP, with dTMP, CMP and FAD beside
them, all competing for one surface site; those arms are not touched.
dAMP is the one substrate the event names that had no arm, even though
the midpoint for it is already quoted in that file.

Measured. Heuts et al. 2012 (PMID 22997138) measured matched saturation
curves on the human enzyme, and l10_nt5e records the panel: AMP 3.8,
GMP 6.5, IMP 7.1, dTMP 8, UMP 31.6, CMP 56.4, dAMP 114 and NMN 880
micromolar. The 114 micromolar dAMP midpoint is used here at the 1 mM/U
convention of l10_nt5e, so 0.114 U. Borrowed: the 1/T saturated
turnover and the Zn2+ loading assumption, both from l10_nt5e. Assumed:
equal maximal rate to AMP, because that panel reports no dAMP Vmax. The
assumption is mild in effect, since the elevenfold weaker binding
against the 0.0105 U AMP midpoint already makes this the minor route
whenever both are present.

Competition. The denominator rebuilds l10_nt5e's, with every substrate
of that site at its own midpoint plus the dAMP term, so this arm
competes with all of them. The reverse is one-way: the arms in l10_nt5e
keep their original denominator, because adding a substrate to its
EctoNucleotidase would change a class that ten modules import through.
Total site capacity is therefore overstated when dAMP is supplied beside
the others, and exact when it is supplied alone. The limiting partner
the question asks after is the site itself, not the substrate.

Where the material goes. The outside dAMP pool is declared here with a
zero start, as a bath pulse, which is the convention l10_nt5e uses for
external dTMP and GMP. Its product is the outside deoxyadenosine pool of
l10_ecto_ada, so the nucleoside released is what ecto-ADA deaminates to
outside deoxyinosine and what CNT2 then imports; the phosphate joins the
shared outside pool l06_plpp3 owns, which the NaPi transporters and the
ectonucleotidases share. l10_nt5e cannot import l10_ecto_ada itself:
that would close a loop through l08_cnt2, which imports l10_nt5e, which
is why that file notes it declares outside guanosine locally. Putting
this arm in its own module keeps the dependency one way.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_plpp3 import phosphate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ecto_ada import da_out
from runs.contributions.l10_nt5e import active, amp, cmp, dtmp, fad, gmp, imp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DeoxyAdenylateArm(Component):
    source = (
        "P21589 R-HSA-109278, Heuts et al. 2012 (PMID 22997138) dAMP "
        "apparent Km 114 micromolar on the human enzyme, at the 1 mM/U "
        "convention of l10_nt5e. Every other substrate of that site "
        "enters the denominator at the midpoint l10_nt5e gives it, so "
        "they limit this arm. Equal maximal rate to AMP is assumed, no "
        "dAMP Vmax being reported. Buffered water, permissive Zn2+ "
        "loading and one phosphate released per nucleoside, all as in "
        "l10_nt5e. No intracellular dAMP is reachable from this face."
    )
    enzyme: Stock = reads_amount(U)
    damp: Stock = reads_amount(U)
    deoxyadenosine: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    dtmp: Stock = reads_amount(U)
    imp: Stock = reads_amount(U)
    gmp: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    flavin: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    # Midpoints as l10_nt5e sets them. The leading 1 keeps the
    # denominator from emptying when every pool is zero.
    _d = damp / (0.114 * U)
    _load = (1 + amp / (0.0105 * U) + dtmp / (0.008 * U) + imp / (0.0071 * U)
             + gmp / (0.0065 * U) + cmp / (0.0564 * U) + flavin / (18.4 * U) + _d)
    release_deoxyadenosine = cycle(
        rate=turnover * enzyme * _d / _load,
        per_cycle=[move(1, damp, deoxyadenosine), form(1, pi)],
        publish_extent=True,
    )


outside_damp = cell.stock(cytosol, "damp_outside", U)
parts: tuple[Component, ...] = (
    DeoxyAdenylateArm(enzyme=active, damp=outside_damp, deoxyadenosine=da_out,
                      amp=amp, dtmp=dtmp, imp=imp, gmp=gmp, cmp=cmp, flavin=fad,
                      pi=phosphate).named("l06b_nt5e_damp_hydrolysis"),
    # This arm is the pool's only consumer today, but a bath pulse is meant
    # to be shared with the transporters that take dAMP's product, so the
    # owner publishes the ceiling now rather than leaving it to the second
    # consumer. Surface NT5E sites keep the policy l10_nt5e publishes.
    Access(pool=outside_damp).named("l06b_damp_outside_access"),
)
# Only the outside dAMP pool is declared here, with a zero start: nothing in
# this cell makes extracellular dAMP, so it is an unknown supplied as a bath
# pulse and not a zero steady state. The enzyme, its supply and its loss stay
# with l10_nt5e, and outside deoxyadenosine with l10_ecto_ada. Compare
# adenosine and deoxyadenosine release, and ecto-ADA extent, at matched
# surface sites with dAMP supplied alone and beside AMP.
start: dict[Stock, Quantity] = {outside_damp: 0 * U}
