"""P56706 on Q9ULW2. WNT7B, FZD10 and LRP5 make a canonical-competent set.

PMID 15923619 (Wang, Shu, Lu and Morrisey, Mol Cell Biol
2005;25:5022-5030) carries this signed edge and resolves the step:
Wnt7b binds Fzd1 and Fzd10 at the cell surface and, together with LRP5,
activates canonical beta-catenin-dependent signalling and not the
noncanonical pathway, in a cell-type-specific way; Fzd10 is expressed in
airway epithelium during lung development and LRP5 in airway epithelium
and the muscular layer of large vessels. So the physiological step is
ligand binding to the receptor followed by LRP5 coreceptor engagement,
which is the canonical entry, and the record restricts the output to the
canonical arm. No affinity, rate or reporter number is given.

What is built, and on what. Neither WNT7B nor FZD10 was in this cell;
LRP5 is, as the surface cohort of l06_ndp_lrp5, which Norrin and FZD4
engage there. This module adds the secreted WNT7B aliquot and the
surface FZD10 cohort, binds one ligand per receptor, and then engages
one surface LRP5 and takes the first GSK3B priming mark, reusing the
l06_ndp_lrp5 engagement unchanged so the two ligands reach the
coreceptor on one scale. The Fzd1 arm the same paper reports is left
out, unknown here and not zero, and no noncanonical branch is added,
which the record rules out for this ligand.

What changes for a downstream partner of FZD10. Every WNT7B-FZD10 pair
that engages a coreceptor takes one surface LRP5 out of the pool the
Norrin and FZD4 route of l06_ndp_lrp5 draws on, so Norrin signalling
falls as WNT7B rises at fixed LRP5, and the primed coreceptor this
module makes is the species the dual CK1 marking and Axin capture act on
there. One ATP is spent per priming mark from the shared cytosolic pool.

Where this stops, and why. The chain ends at the primed coreceptor
rather than continuing to the dual mark and Axin retention: mobile_axin
in l06_cdk14 is already spent by that module and by the Norrin LRP5
route and carries no allocation policy, so a third consumer should wait
until that pool has one. The beta-catenin output the record measures is
therefore one step beyond what is wired here, which is unknown in this
module, not zero.

Values. From the record: the surface binding of Wnt7b to Fzd10, the
requirement for LRP5 and the restriction to the canonical arm. Not in
it: any affinity, rate, stoichiometry or cell line for the binding
assay. Borrowed: the 1/(U T) association and 0.5/T release of the
Norrin capture in l06_ndp, and the LRP5 engagement and first priming of
l06_ndp_lrp5, which themselves borrow the LRP6 values of l06_wnt1.
Assumed: one WNT7B per FZD10 and one productive LRP5 per bound pair, the
convention used for the Norrin pair; an optional secreted WNT7B aliquot
and an optional FZD10 surface cohort, both off by default, since no
Translation in this cell makes either and their amounts are unknown, not
zero; and a 10 T free receptor lifetime, as for surface LRP5. Lung and
vascular expression is context the cell does not represent.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_ndp as ndp
from runs.contributions.l06_ndp_lrp5 import LrpFiveEngagement, free as lrp5
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Wnt7bCapture(ndp.NorrinCapture):
    source = (
        "PMID 15923619: Wnt7b binds Fzd10 at the cell surface. "
        "Direction only; no affinity or rate is reported. Keep the "
        "l06_ndp capture scale, 1/(U T) association and 0.5/T release, "
        "with one ligand per receptor. Unlike Norrin this ligand is a "
        "monomer, so no dimer step is taken."
    )


class Wnt7bCoreceptor(LrpFiveEngagement):
    source = (
        "PMID 15923619: Wnt7b acts with Fzd10 and LRP5 to activate the "
        "canonical pathway. Reuse the l06_ndp_lrp5 engagement and first "
        "GSK3B priming of LRP5 unchanged, so Norrin and WNT7B reach the "
        "same coreceptor on one scale. One productive LRP5 per bound "
        "pair, as assumed there. The primed form it makes is the "
        "substrate of the dual marking and Axin capture in that module."
    )


ligand, receptor, pair, ternary, primed = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "extracellular_wnt7b", "surface_fzd10", "wnt7b_fzd10",
        "wnt7b_fzd10_lrp5", "wnt7b_lrp5_primed",
    )
)
parts: tuple[Component, ...] = (
    Wnt7bCapture(ligand=ligand, receptor=receptor, occupied=pair).named("l12_wnt7b_fzd10_binding"),
    Wnt7bCoreceptor(ligand=pair, receptor=lrp5, engaged=ternary, kinase=ndp.client,
                    product=primed, atp=ndp.atp_c, adp=ndp.adp_c).named("l12_wnt7b_lrp5_priming"),
    Access(pool=ligand).named("l12_extracellular_wnt7b_access"),
    Access(pool=receptor).named("l12_surface_fzd10_access"),
    Access(pool=pair).named("l12_wnt7b_fzd10_access"),
    Access(pool=ternary).named("l12_wnt7b_lrp5_access"),
    *(synthesis(s, 0 * U / T, source=note) for s, note in (
        (ligand, "Optional secreted WNT7B aliquot, off by default. No Translation in "
                 "this cell makes WNT7B and the extracellular amount is unknown, not zero."),
        (receptor, "Optional surface FZD10 cohort, off by default. FZD10 was absent from "
                   "this cell; airway epithelial expression is context it cannot hold."),
    )),
    degradation(receptor, 0.1 / T, source=(
        "Assume a 10 T free receptor lifetime, as for surface LRP5 in l06_ndp_lrp5. "
        "Bound and engaged receptor is protected over this pulse."
    )),
)
# surface_lrp5 keeps its one policy in l06_ndp_lrp5 and the GSK3B client
# and nucleotide pools keep theirs. Pair, ternary and primed each retain
# one WNT7B and one FZD10; the last two also retain one LRP5.
# Compare primed coreceptor, free surface LRP5 and Norrin-LRP5 engagement
# across WNT7B input at fixed FZD10, then across FZD10 at fixed WNT7B.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
