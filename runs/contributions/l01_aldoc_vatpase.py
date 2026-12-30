"""P09972 aldolase C and P36543 V-ATPase subunit E1. Vary available
aldolase C at fixed mRAVE and compare assembled V-ATPase, the pump's
ATP request and the separate V1 and VO sets left for the other
assembly routes (mRAVE in l10_rave, the DMXL2 form in l11_dmxl2).

PMID 11399750 (Lu 2001, J Biol Chem 276:30407; two-hybrid, pulldown,
bovine kidney microsomes, mouse osteoclast cultures, yeast): aldolase
binds the E subunit directly and is isolated with intact V-ATPase.
Aldolase substrates and products did not change the interaction. In
yeast lacking aldolase the V1 domain comes off VO. Demonstrated: the
direct E contact and loss of assembled pump without aldolase.
Assumed: the size of the effect, the transfer from yeast to a human
cell, and aldolase C standing for the bound isoform in a neural
context. The paper does not separate the isoforms.

The result is a holding effect. It is written as an aldolase-dependent
rejoining of separate sets, because the separation rate has its one
owner in l10_rave. The sign is the same: more aldolase, more assembled
pump. Aldolase is read and kept, one event rejoins one set, and no
fructose bisphosphate dependence is added, following the paper. The
glycolytic activity of aldolase C is not modeled here, so this file
makes no claim about its flux. Hepatocyte E1 copies and half-lives in
the entry do not give a spare fraction and are not used.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10_rave import assembled, inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AldolaseHold(Component):
    source = (
        "PMID 11399750 gives direction only. Assumed 0.25/(U T), "
        "half the 0.5/(U T) mRAVE assembly of l10_rave, so that at "
        "1 U each the dedicated factor still does two thirds of "
        "the rejoining. This effective rate absorbs the unresolved "
        "choice between faster joining and slower separation."
    )
    aldolase: Stock = reads_amount(U)
    sectors: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    holding = parameter(0.25 / (U * T), nonnegative=True)
    rejoin = flow(source=sectors, target=pump, rate=holding * aldolase * sectors,
                  publish_total=True)


# Owned here: available aldolase C, counted as tetramer equivalents.
# The separate sets keep their owner and their one policy
# (v1_v0_mrave_access in l11_dmxl2). The assembled pump is only added
# to here. Aldolase C has one route out, its loss, and no policy.
aldoc = cell.stock(cytosol, "available_aldoc_tetramer", U)
parts: tuple[Component, ...] = (
    AldolaseHold(aldolase=aldoc, sectors=inactive, pump=assembled).named("l01_aldoc_holds_v_atpase"),
    synthesis(aldoc, 0 * U / T, source=(
        "Optional neural aldolase C supply, off by default. No Translation "
        "makes ALDOC yet. The amount is unknown and not zero."
    )),
    degradation(aldoc, 0.05 / T, source="Assume a 20 T lifetime. The only loss of aldolase C."),
)
start: dict[Stock, Quantity] = {aldoc: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_aldoc = measured_lifetime("ALDOC", aldoc)
parts = life_aldoc.renew(parts)
start.update(life_aldoc.start)
