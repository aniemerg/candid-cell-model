"""Junction-recruited SMURF1 removes membrane RHOA under TGF-beta input.

Reactome R-HSA-2160935 (release 99): SMURF1 (Q9HCE7), held at tight
junctions by phosphorylated PARD6A in the TGF-beta receptor complex,
ubiquitinates RHOA, which is then degraded and the junction comes
apart. PMID 15761148 (cultured mammary epithelial cells): the type II
receptor phosphorylates Par6 on Ser345, which recruits Smurf1 and
lowers junctional RhoA. PMID 14657501 (cultured cells): Smurf1, not
Smurf2, lowers RhoA through the proteasome, and as recalled from that
paper it prefers GDP-bound or empty RhoA. No rate is reported.

The cell had SMURF1, the active receptor and membrane RHOA, and no
PARD6A. Add the smallest chain that keeps the effect conditional:
an optional junctional PARD6A cohort, its Ser345 mark by the active
receptor of l10_tgfbr1 (read as the kinase-competent complex that
holds TGFBR2), reversible docking of the SMURF1 of l09_smurf1
(R-HSA-2160932), then capture and tagging of the GDP-bound membrane
RHOA of l05_ggtase. The docked ligase returns at tagging and stays
on PARD6A. Tagged RHOA joins the tagged GDP-RHOA stock of l09_kctd13,
which already owns its proteasome slot, GDP release and peptides.

Reuse competes at two places. A captured RHOA can escape back to the
membrane pool that GEFs load and GDI extracts. Docked SMURF1 can
leave PARD6A for RUNX2 and SMAD7. RHOA is resupplied only by its
own translation in l05_ggtase, so no synthesis is added. This is a
second ligase beside CRL3-KCTD13 on the same RHOA and the same exit.

Silent without PARD6A and an active receptor pulse. Compare
RHOA-GTP, DIAPH1 growth and ROCK outputs at equal GEF as the
receptor pulse varies. Junction integrity itself is not a stock
here. Count SMURF1 also in the two docked stocks and RHOA in the
held stock beside the l09_kctd13 states. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_ggtase import membrane as rhoa_gdp
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_kctd13 import tagged
from runs.contributions.l09_smurf1 import active as smurf1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_tgfbr1 import active as receptor
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Par6Mark(Component):
    source = (
        "PMID 15761148 Ser345. Assumed 1/(U U T) at unit active "
        "receptor and ATP, borrowed from the SMAD2 transfers of "
        "l10_tgfbr1. One ATP per mark. The receptor is read and not "
        "consumed. No phosphatase is assigned over the pulse."
    )
    kinase: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * site * atp,
                 per_cycle=[move(1, site, marked), move(1, atp, adp)], publish_extent=True)


class Par6Recruitment(InhibitorBinding):
    source = (
        "R-HSA-2160932, PMID 15761148. Assumed one SMURF1 per marked "
        "PARD6A, 1/(U T) capture and 2 T residence, the contact "
        "values used for other SMURF1 partners."
    )


class JunctionalRhoTagging(Recognition):
    source = (
        "R-HSA-2160935, PMID 14657501. Assumed. Borrow the FEM1A "
        "values: capture and transfer 1/(U T) each, escape 0.5/T. One "
        "charged package per RHOA pools HECT loading, transfer and "
        "chain length. Only GDP-bound membrane RHOA is exposed."
    )


par6, marked, docked, held = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "junctional_pard6a", "junctional_pard6a_ps345", "pard6a_ps345_smurf1",
        "pard6a_ps345_smurf1_rhoa_gdp",
    )
)
parts: tuple[Component, ...] = (
    synthesis(par6, 0 * U / T, source="Optional junctional PARD6A cohort. No Translation makes it yet."),
    degradation(par6, 0.1 / T, source="Assume 10 T unmarked lifetime. Marked and docked forms protected."),
    Access(pool=par6).named("l09_junctional_pard6a_access"),
    Par6Mark(kinase=receptor, site=par6, marked=marked, atp=atp_c,
             adp=adp_c).named("l09_pard6a_s345_mark"),
    Par6Recruitment(inhibitor=smurf1, partner=marked, bound=docked).named("l09_pard6a_smurf1_docking"),
    Access(pool=docked).named("l09_pard6a_smurf1_access"),
    JunctionalRhoTagging(free=docked, client=rhoa_gdp, complexed=held, donor=donor,
                         tagged=tagged).named("l09_smurf1_rhoa_tagging"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
