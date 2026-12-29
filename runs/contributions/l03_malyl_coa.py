"""RH-26193. The ATP-specific succinate-CoA ligase also makes malyl-CoA.

UniProtKB 2026_04 lists RHEA:26193 for both subunits of the ATP-specific
succinate-CoA ligase, SUCLG1 P53597 and SUCLA2 Q9P2R7 in mitochondria:
(S)-malate + ATP + CoA gives (S)-malyl-CoA + ADP + phosphate
(PMID 40108300, not read beyond the entry). The same entry work gives
CLYBL the malyl-CoA thioesterase activity that l11_clybl already runs,
hydrolysing the ester back to malate and CoA.

So this cell could clear malyl-CoA but could not make it: that pool was
an optional input with no producer. Here the assembled SUCLG1:SUCLA2
heterodimer of l10_sucla2, the enzyme that phosphorylates ADP from
succinyl-CoA in the cycle, also ligates matrix malate of l03_slc25a1 to
free CoA, spending one ATP and releasing phosphate.

Another component sees a futile loop around malate with a real cost.
Each turn of ligation and CLYBL hydrolysis returns the malate and the
CoA but leaves one ATP as ADP and phosphate, which ATP synthase, the
carriers and the matrix kinases all see. The ligase is the one that
also makes ATP from succinyl-CoA, so this side reaction and that step
share an enzyme, and the malate drawn here is malate not exchanged for
cytosolic citrate by SLC25A1 or isocitrate by l03_slc25a1_isocitrate.
Clearance of the ester depends on CLYBL, so when CLYBL is low the ester
accumulates and holds its CoA.

Rate. The Rhea entry gives the reaction and the compartment but no
constant that this file could use, and PMID 40108300 was not read.
Assumed: a tenth of the 1/T maximal turnover of the succinyl-CoA step
in l10_sucla2, with 1 U midpoints for malate, CoA and ATP, since the
canonical substrate of this enzyme is the succinate pair and malate is
reported as an additional activity. Raise it to the full value for the
equal-rate comparison. The reverse direction, which would consume the
ester and make ATP, is not added, since no physiological direction is
stated for it. Matrix malate starts empty in l03_slc25a1, so the
default cell is unchanged. Carbon, CoA and adenylate each balance
within the reaction. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_slc25a1 import malate_m
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l10_sucla2 import active
from runs.contributions.l11_clybl import ester


class MalylLigation(Component):
    source = (
        "RHEA:26193 through UniProt for SUCLG1 and SUCLA2, with PMID "
        "40108300 cited there and not read here. Assumed 0.1/T maximal "
        "turnover, a tenth of the succinyl-CoA step of l10_sucla2, with "
        "independent 1 U midpoints for malate, free CoA and ATP. "
        "Protons buffered. The enzyme is read and retained."
    )
    enzyme: Stock = reads_amount(U)
    malate: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    ligate = cycle(
        rate=turnover * enzyme * malate / (1 * U + malate) * free / (1 * U + free)
             * atp / (1 * U + atp),
        per_cycle=[spend(1, malate), spend(1, free), spend(1, atp),
                   form(1, ester), form(1, adp), form(1, pi)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    MalylLigation(enzyme=active, malate=malate_m, free=coa, ester=ester, atp=atp_m,
                  adp=adp_m, pi=phosphate).named("l03b_scs_malyl_coa_ligation"),
)
# Malate, CoA, ATP, phosphate, the ester and the enzyme keep their
# owners' policies in l03_slc25a1, l03_pdk4, l10_exchange,
# l10_respiration, l11_clybl and l10_sucla2. Illustrative: supply matrix
# malate and compare ATP, free CoA and the ester with CLYBL present and
# at zero.
start: dict[Stock, Quantity] = {}
