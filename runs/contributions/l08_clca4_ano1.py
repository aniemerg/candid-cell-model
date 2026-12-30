"""Hold ANO1 at the surface with secreted CLCA4.

R-HSA-9659568 gives CLCA4 (Q14CN2) the regulation role on the ANO1
chloride exit that l08_ano1 already owns, with its calcium gating, its
apical thyroid context and its shared halide pools. The channel is
there; its regulator is not. The accepted mechanism for the family is
not a change in unitary conductance: secreted CLCA1 raises
TMEM16A/ANO1 current by stabilising the channel at the cell surface, so
the current rises with surface density (Sala-Rabanal, Yurtsever, Berry
and Brett, eLife 4:e05875, 2015, human cells with conditioned medium
and surface biotinylation; Yurtsever et al., J Biol Chem 2012, PMID
22946059, the self-cleaving metalloprotease domain that releases the
active N-terminal fragment, one of the event's own references). That is
the step added here, and it is the one the evidence supports.

CLCA4 for CLCA1 is a borrowed, same-family inference: the event assigns
CLCA4 the regulation role, and the two are secreted CLCA proteins, but
the surface-stabilisation experiments were done with CLCA1. The
self-cleavage step is absorbed: the pool here is already the active
released form, not the full-length precursor.

Opposing changes. Free CLCA4 falls as it is captured and returns when
it is released, and ANO1 pores move between the unprotected surface
state of l08_ano1, which is retrieved at 0.1/T, and this protected
state, which is not. The held pores keep conducting, so the cell sees a
larger standing conducting pool at the same calcium: cytosolic chloride
of l06_slc6a14 falls faster into the follicular lumen, iodide follows,
and the pendrin exchange of l08_pendrin and the ANO2 and NKCC1 draws on
the same cytosolic chloride all see it.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l08_ano1 import ThyroidHalides, active
from runs.contributions.l08_cln7 import iodide
from runs.contributions.l08_pendrin import lumen_cl, lumen_i
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceStabilisation(Component):
    source = (
        "eLife 4:e05875 (2015) and PMID 22946059. No association rate or "
        "affinity is published for either CLCA with ANO1, so borrow the "
        "1/(U T) capture and 0.5/T release the cell uses for surface and "
        "junctional contacts, as in l05_arfgap1_p24 and l12_clca2. One "
        "released CLCA4 fragment per protected pore: the stoichiometry is "
        "unresolved and one is the minimal reading. The regulator is "
        "retained, not consumed, and is returned when the pore is "
        "released. Protection is modelled as the limiting case, no "
        "retrieval at all while bound, rather than a slower retrieval; it "
        "is what makes the effect visible and it is replaceable with a "
        "measured retrieval rate for the bound state."
    )
    regulator: Stock = reads_amount(U)
    pores: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    hold = cycle(rate=capture * regulator * pores,
                 per_cycle=[move(1, pores, protected), move(1, regulator, held)],
                 publish_extent=True)
    let_go = cycle(rate=release * protected,
                   per_cycle=[move(1, protected, pores), move(1, held, regulator)])


regulator, held, protected = (
    cell.stock(cytosol, name, U) for name in
    ("released_clca4", "ano1_bound_clca4", "clca4_protected_ano1_pores")
)
parts: tuple[Component, ...] = (
    SurfaceStabilisation(regulator=regulator, pores=active, protected=protected,
                         held=held).named("l08_clca4_ano1_stabilisation"),
    # The protected pore conducts on the same terms as the unprotected
    # one: reuse the l08_ano1 component rather than restating its gating,
    # permeability and halide partners, so a change there reaches both.
    ThyroidHalides(pores=protected, ca=calcium, ci=chloride_in, co=lumen_cl,
                   ii=iodide, io=lumen_i).named("l08_clca4_protected_ano1_halides"),
    # Optional pulse paired with the optional channel pulse of l08_ano1,
    # so the standing cell is unchanged until both are supplied. Assumed
    # 10 T residence for the released fragment near the surface, borrowed
    # from the channel it holds; CLCA4 is not in the cited hepatocyte copy
    # table and the thyroid context has no figure of its own.
    synthesis(regulator, 0 * U / T, source="Optional released CLCA4 pulse at the apical surface."),
    degradation(regulator, 0.1 / T, source="Borrow the 10 T ANO1 surface residence of l08_ano1."),
)
# Accounting. CLCA4 is conserved over released, held and its loss, which
# reaches the released form only. ANO1 pores are conserved over the
# surface pool of l08_ano1, this protected pool and that module's
# retrieval, which no longer applies while a pore is held. Chloride and
# iodide totals are unchanged in form: both instances move the same
# halides across the same membrane.
# Illustrative comparison, not a prediction: supply the l08_ano1 channel
# pulse and vary released CLCA4 at fixed calcium, then read follicular
# chloride and iodide against the pendrin exchange extent. Implemented
# without execution; no run has exercised this.
start: dict[Stock, Quantity] = {regulator: 0 * U, held: 0 * U, protected: 0 * U}

parts = (*parts, *shared_draws(regulator))
