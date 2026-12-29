"""R-HSA-9929935. Cyclin A2-CDK1 marks CDC25B for proteasomal loss.

Supply cytosolic CDC25B with the Thr14-phosphorylated cyclin B-CDK1
cohort that Myt1 makes in l11_pkmyt1 and compare its recovery with and
without cytosolic cyclin A2-CDK1. CDC25B is the first consumer of that
cohort. Each recovery returns one mobile cyclin B-CDK1, which can re-dock
on Myt1 or re-enter the nucleus, and releases one phosphate. Each mark
by cyclin A2-CDK1 uses one ATP and moves one CDC25B to a short-lived
form that no longer recovers kinase. So cyclin A2-CDK1, fed through CAK
and export, limits how long the cytosolic phosphatase lasts. Both
enzymes are catalysts and are retained in their own steps.
Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_fmnl2 import enzyme as ccna_cdk1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_pkmyt1 import mobile, modified
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class StarterPhosphatase(Component):
    source = (
        "Reactome R-HSA-9929935, P30305 with P20248 and P06493. Baldin "
        "et al. 1997 J Biol Chem 272:32731 (PMID 9407044), in vitro and "
        "in human cells: CDC25B is degraded by the proteasome, and this "
        "depends on phosphorylation by CDK1-cyclin A but not by "
        "CDK1-cyclin B. No site occupancy or rate is given. Lincoln et "
        "al. 2002 Nat Genet 30:446 (PMID 11912493), mouse: oocytes "
        "without Cdc25b stay in prophase with low MPF, which supports "
        "CDC25B acting on the inhibited cyclin B-CDK1 cohort used here. "
        "Borrowed: the l06_wee1 CDC25C 1/(U T) dephosphorylation and "
        "the 1/(U² T) kinase transfer at unit ATP used by the other "
        "CDK1 substrates. "
        "Assumed: one mark is enough, the marked form is inactive and "
        "is not dephosphorylated, and its 0.5/T removal lumps "
        "ubiquitination and the proteasome. The Thr14 cohort carries no "
        "Tyr15 phosphate in this pulse, so one phosphate is released. "
        "Water is buffered."
    )
    phosphatase: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    recover = cycle(
        rate=hydrolysis * phosphatase * inhibited,
        per_cycle=[move(1, inhibited, recovered), form(1, pi)], publish_extent=True,
    )
    mark = cycle(
        rate=transfer * kinase * phosphatase * atp,
        per_cycle=[move(1, phosphatase, marked), move(1, atp, adp)], publish_extent=True,
    )


cdc25b, marked = (cell.stock(cytosol, key, U) for key in ("cytosolic_cdc25b", "cdc25b_ccna_cdk1_marked"))
parts: tuple[Component, ...] = (
    StarterPhosphatase(phosphatase=cdc25b, inhibited=modified, recovered=mobile, pi=phosphate_c,
                       kinase=ccna_cdk1, marked=marked, atp=atp_c, adp=adp_c).named("l10_cdc25b_ccna2_cdk1"),
    Access(pool=cdc25b).named("l10_cytosolic_cdc25b_access"),
    synthesis(cdc25b, 0 * U / T, source="Optional G2 CDC25B supply. No Translation makes it."),
    degradation(cdc25b, 0.1 / T, source="Assumed 10 T basal lifetime, as for new CDC25C in l06_wee1."),
    degradation(marked, 0.5 / T, source="Assumed 2 T removal of the marked form (PMID 9407044, no rate given)."),
)
start: dict[Stock, Quantity] = {cdc25b: 0 * U, marked: 0 * U}
