"""R-HSA-1483121. CDS1 makes the CDP-DAG that PI synthesis spends, so
the ER phosphatidate pool and the CTP pool now both reach
phosphatidylinositol.

Both ends of this step were already in the cell and unconnected.
l10_ctdnep1 owns the ER phosphatidate pool, drawn on by the lipin-type
phosphatase route, the acyltransferases and the transfer proteins under
its shared draw; l05_impa1 owns the ER CDP-DAG pool and spends it with
CDIPT and inositol to make phosphatidylinositol, releasing CMP, but
nothing produced it, so that pool was a supplied pulse. This is the
reaction between them.

Evidence. R-HSA-1483121 with its references, PMID 3718705 and PMID
9407135, for the CDP-diacylglycerol synthase reaction and the human
enzymes: CDS1 (O43688) is an ER membrane protein that condenses
phosphatidate with CTP to give CDP-diacylglycerol and pyrophosphate,
with magnesium required. The event names CDS1; CDS2 is the paralog that
catalyzes the same step and is not built here, so nothing claims which
carries the flux. The mitochondrial route to CDP-DAG, which feeds
cardiolipin through the matrix pools of l03_crls1 and l01_serac1, is a
different enzyme in a different compartment and is untouched.

Assumed: the kinetics. No turnover number or Km in these units was
carried here, so the rate is the house 1/T at unit enzyme with 1 U
midpoints for both substrates, and magnesium, water and protons are
buffered as in the other ER lipid steps. Neither denominator can vanish.
The enzyme is read and retained rather than occupied, so no
enzyme-substrate complex is counted; what that absorbs is the enzyme's
residence at the membrane and its two-substrate order, neither resolved.

What limits the step and what sees the change. Two inputs, each already
contested. Phosphatidate is the branch point of ER glycerolipid
synthesis, so taking it here is taking it from the diacylglycerol route
and the transfer proteins that share that pool. CTP is the pool l12_sgpl1
owns, which the RNA end-addition and phospholipid head-group modules
already spend under its single allocation policy, so a CTP shortage
stops this step before the phosphatidate runs out. Downstream the
product is no longer an input: CDIPT in l05_impa1 turns it into
phosphatidylinositol with free inositol, and the pyrophosphate released
here joins the cytosolic pool l05_dtd1 owns, where the pyrophosphatases
return phosphate and l05b_nudt5_atp can spend it with ADP-ribose. One
phosphatidate, one CTP, one CDP-DAG and one pyrophosphate per turnover,
so the phosphate count closes.

Implemented and parse-checked only. Not exercised in a run.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l05_impa1 import donor as cdp_dag
from runs.contributions.l10_ctdnep1 import pa
from runs.contributions.l12_sgpl1 import ctp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CdpDagSynthesis(Component):
    source = (
        "R-HSA-1483121, PMID 3718705 and PMID 9407135: the human ER "
        "CDP-diacylglycerol synthase condenses phosphatidate with CTP, "
        "releasing pyrophosphate, with magnesium required. Measured: the "
        "reaction, its compartment and its requirement. Assumed: all of "
        "the kinetics, at the house 1/T unit-enzyme turnover with 1 U "
        "midpoints for phosphatidate and CTP, and a reference abundance "
        "of 1 U held by the balanced supply and loss below. Magnesium, "
        "water and protons buffered. The enzyme is read and retained, so "
        "no enzyme-substrate complex is counted and no substrate order "
        "is implied."
    )
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    lipid_half = parameter(1 * U, within=(0.001, 1000))
    nucleotide_half = parameter(1 * U, within=(0.001, 1000))
    condense = cycle(
        rate=turnover * enzyme * lipid / (lipid_half + lipid)
        * nucleotide / (nucleotide_half + nucleotide),
        per_cycle=[spend(1, lipid), spend(1, nucleotide), form(1, product), form(1, released)],
        publish_extent=True,
    )


# Declared and owned here: only the enzyme, with its one supply and one
# loss, since no CDS1 message or translation is modeled. The
# phosphatidate keeps its owner (l10_ctdnep1) with its shared draw, the
# CTP l12_sgpl1 with the policy l03_slc25a36 holds for it, the CDP-DAG
# pool l05_impa1 and the pyrophosphate l05_dtd1. Nothing draws on a pool
# declared here, so it needs no policy.
enzyme = cell.stock(cytosol, "active_cds1", U)
# CDS1 forms a 2-chain enzyme. Mature CDS1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
cds1_assembly = homomer(
    "CDS1", cytosol, enzyme, ((1, 1, 2),),
    particles=False, association=2 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q92903 (CDS1), RHEA:16229, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    CdpDagSynthesis(enzyme=enzyme, lipid=pa, nucleotide=ctp, product=cdp_dag, released=ppi,
                    ).named("l05b_cds1_cdp_dag_synthesis"),
    synthesis(cds1_assembly.chain, 0.05 * U / T, source=(
        "Unknown, not zero: no CDS1 abundance was supplied. A synthetic "
        "supply balancing the 1 U reference against the loss below, as "
        "the other ER enzymes in this cell are held. It absorbs "
        "transcription, translation and membrane insertion."
    )),
    degradation(enzyme, 0.05 / T, source=(
        "Assume a 20 T mean lifetime, slow against the reaction, as for "
        "the other resident ER enzymes here."
    )),
)
# Reference abundance, not a measurement. Compare CTP present or scarce
# at matched phosphatidate: the CDP-DAG that l05_impa1 starts with as a
# pulse is then made rather than given, so phosphatidylinositol output
# follows the phosphatidate branch point and the CTP pool instead of an
# initial condition.
start: dict[Stock, Quantity] = {enzyme: 1 * U}
parts = (*parts, *cds1_assembly.parts)
start.update(cds1_assembly.start)
