"""R-HSA-9971123. CRAT also takes the valine-derived C4 unit onto carnitine.

l07_crat runs the matrix carnitine acetyltransferase as a reversible
acetyl reservoir and says what it leaves out: "No short-chain ester export
here". This is the branched-chain half of the same enzyme. The isobutyryl-
CoA comes from the valine branch of BCKDH and is the substrate l03_acad8
oxidizes toward HIBCH; CRAT can instead move its acyl group to carnitine,
giving isobutyrylcarnitine and returning the CoA.

What limits the step and what the change reaches. Three shared pools
converge on one enzyme. The matrix carnitine is the counter-substrate the
SLC25A20 shuttle of l03_bbox1 needs for palmitoylcarnitine exchange and
that the acetyl reservoir in l07_crat already competes for, so a
branched-chain load takes carnitine away from long-chain import. The
isobutyryl-CoA is the pool ACAD8 oxidizes and that l03_isobutyrylglycine
conjugates, so esterification competes with both for the same C4 unit.
And the CoA that comes back goes to the matrix pool PDC and OGDH need,
which is the point of the reaction: it frees CoA while parking the acyl
group in a form that can leave. CRAT itself is an optional matrix cohort
in l07_crat and starts empty, so this branch is a switch, as the acetyl
branch is.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_acad8 import isobutyryl
from runs.contributions.l03_bbox1 import inner
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l07_crat import CarnitineBuffer, active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class IsobutyrylBuffer(CarnitineBuffer):
    source = (
        "Measured: Reactome R-HSA-9971123, 'CRAT transfers ISB to CAR', in "
        "branched-chain amino acid catabolism, with CRAT (P43155) as the "
        "catalyst group, one isobutyryl-CoA and one carnitine in and one "
        "isobutyrylcarnitine and one CoA out. Violante et al. 2013 Biochim "
        "Biophys Acta 1832:773 (PMID 23485643), 'Substrate specificity of "
        "human carnitine acetyltransferase: Implications for fatty acid and "
        "branched-chain amino acid metabolism', is the event's reference and "
        "is what establishes that the branched-chain acyl-CoAs of valine, "
        "leucine and isoleucine catabolism are CRAT substrates at all. "
        "Borrowed: the whole reversible equation and both 1/(U^2 T) dilute "
        "coefficients from the acetyl branch in l07_crat, which this "
        "subclasses, together with its enzyme pool, its optional supply and "
        "its loss, so the two branches differ only in the acyl group and can "
        "be compared on one enzyme; the matrix carnitine of l03_bbox1 and "
        "the matrix CoA of l03_pdk4. "
        "Assumed: that the isobutyryl and acetyl branches run at the same "
        "coefficients. Violante et al. measured a specificity profile across "
        "acyl-CoAs and this cell transfers no number from it, so equality is "
        "a placeholder and the first value to replace; the direction their "
        "work supports is that the short branched-chain esters form "
        "appreciably but not as readily as acetylcarnitine, which would make "
        "the forward constant here the smaller of the two. Also assumed, "
        "following l07_crat: a symmetric equilibrium, with no human tissue "
        "concentration or net flux inferred. The enzyme is retained, and one "
        "carnitine and one C4 acyl unit are counted once in either direction."
    )


ester = cell.stock(matrix, "isobutyrylcarnitine", U)
# The only new stock. Its single draw is the reverse transfer of this same
# component, so it needs no policy of its own for correctness; one is set here
# all the same, where it is declared, because the ester's point is that it can
# leave the matrix and the carrier that would take it is not in this cell yet.
# Everything read from elsewhere already carries one policy: the isobutyryl-CoA
# in l03_isobutyrylglycine, the matrix carnitine in l07_crat. Matrix CoA is
# only formed here.
parts: tuple[Component, ...] = (
    IsobutyrylBuffer(enzyme=active, donor=isobutyryl, carnitine=inner, ester=ester,
                     free=coa).named("l10_crat_isobutyryl_transfer"),
    Access(pool=ester).named("l10_isobutyrylcarnitine_access"),
)
start: dict[Stock, Quantity] = {ester: 0 * U}
