"""R-HSA-5696448. The AWAT2 acylglycerol arm: acyl-CoA plus 2-MAG make DAG.

AWAT2 is already in this cell on its retinoid arms, esterifying all-trans
retinol (l11_awat2) and 11-cis retinol (l10_awat2_cis). Reactome's third
activity for the same enzyme, 2-acylglycerol O-acyltransferase, was
missing. Adding it puts the three routes in competition for one
`er_active_awat2` pool and one palmitoyl-CoA donor, so a 2-MAG load now
slows retinyl ester formation and a retinol load slows this one. The
enzyme's supply and loss stay with their owner, l11_awat2, and stay at the
optional zero pulse: with no AWAT2 cohort supplied this route is silent,
which is the skin and sebaceous-gland restriction Reactome describes.

What limits the step is the acyl-CoA donor, and what another component
sees follows from that. Each transfer takes one palmitoyl-CoA from the
pool CPT1 (l03_bbox1) sends to beta-oxidation and returns one CoA to the
pool ACSL1 (l05_pnpla2) needs to make more of it, so the acylglycerol arm
trades chain oxidation for chain esterification at constant CoA. The DAG
it makes is the surface pool DGKA phosphorylates at one ATP each
(l05_bdkrb2), and the 2-MAG it takes is the one MGLL (l10_mgll) would
otherwise turn into free arachidonate for ALOX12.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l05_bdkrb2 import dag
from runs.contributions.l06_dagla import mono
from runs.contributions.l11_awat2 import enzyme


class AcylglycerolAcyltransfer(Component):
    source = (
        "Measured: Reactome R-HSA-5696448 gives the material balance and "
        "the catalyst, '2-acylglycerol O-acyltransferase activity of AWAT2 "
        "[endoplasmic reticulum membrane]', with MAG and acyl-CoA in and "
        "DAG plus CoA-SH out, one of each. Yen et al. 2005 J Lipid Res "
        "46:2388 (PMID 16106050), human MFAT (AWAT2) expressed in insect "
        "cells and assayed in vitro, reports acyl-CoA dependent synthesis "
        "of acylglycerols, waxes and retinyl esters by this one enzyme, "
        "which is why the three routes here share one enzyme stock. "
        "Turkish et al. 2005 J Biol Chem 280:14755 (PMID 15671038) "
        "identified AWAT1 and AWAT2 as DGAT2-family wax synthases; AWAT1 "
        "is not in this cell, so the catalyst group is AWAT2 alone. "
        "Borrowed: the active AWAT2 stock and its supply and loss from "
        "l11_awat2; the shared palmitoyl-CoA donor and returned CoA that "
        "both retinoid arms already use; and the 0.25/(U T) activity with a "
        "1 U substrate midpoint from the all-trans retinol route in "
        "l11_awat2, taken as the enzyme's nominal scale. "
        "Assumed: that scale for the acylglycerol arm. Yen et al. report "
        "the activity but this cell takes no Km or Vmax from them for it, "
        "so the relative weighting of the retinoid and acylglycerol arms is "
        "a placeholder, not a measured preference; replace it with a "
        "measured MGAT Km and Vmax for human AWAT2 when one is available. "
        "Also assumed: palmitoyl-CoA stands for the generic acyl-CoA of the "
        "event, since it is the cytosolic acyl-CoA this cell resolves, and "
        "the generic DAGLA 2-MAG stands for the event's MAG. Saturation is "
        "written in the 2-MAG and first order in the donor, mirroring the "
        "retinoid arms rather than asserting an ordered mechanism. The "
        "enzyme is retained."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * T), nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    transfer = cycle(
        rate=activity * enzyme * acyl * substrate / (midpoint + substrate),
        per_cycle=[move(1, substrate, product), move(1, acyl, released)],
        publish_extent=True,
    )


# No new stock and no new turnover: the AWAT2 cohort has one owner in
# l11_awat2. The 2-MAG policy is with its owner l06_dagla, and the one
# cytosolic palmitoyl-CoA policy is with its owner l03_bbox1. Chains are
# counted once: the 2-MAG keeps its chain and backbone as it becomes DAG, and
# the donor's chain arrives with it as the CoA leaves.
parts: tuple[Component, ...] = (
    AcylglycerolAcyltransfer(enzyme=enzyme, substrate=mono, acyl=acyl_c, product=dag,
                             released=coa).named("l10_awat2_mag_acyltransferase"),
)
start: dict[Stock, Quantity] = {}
