"""Q05209 PTPN12 (PTP-PEST) and P49023 PXN. The step behind the
reported negative effect is dephosphorylation: PTPN12 associates with
paxillin and clears a paxillin phosphotyrosine, returning it to the
mobile pool. What changes downstream is twofold. Paxillin: the
phosphorylated tracer that PTPRT works on (l01_ptprt) is cleared by a
second phosphatase, so less reaches PTPRT and more mobile paxillin is
available to parvin (l01_parva_pxn). PTPN12: an enzyme working on
paxillin is not working on phospho-BCAR1 (l10_ptpn12), so more
phospho-Cas is left for adhesion assembly (l02_cas).

PMID 9497381 and PMID 10085298 (human and rodent cells, substrate
trapping and focal adhesion assays) report PTP-PEST association with
paxillin and paxillin dephosphorylation, with focal adhesion turnover
changing accordingly; PMIDs 19167335 and 10625692 are later adhesion
reports. A signed database edge is not used on its own: this file
rests on those records' association and dephosphorylation.

Demonstrated: the association and the direction on paxillin
phosphorylation. Assumed: the rate, and the site. The cell keeps one
phospho-paxillin tracer, pY88, named for the PTPRT work, and the
records here do not pin which paxillin tyrosine PTP-PEST clears. As
l10_ptpn12 does for Cas, the tracer is therefore read as one exposed
paxillin phosphotyrosine rather than as Y88 specifically. If a later
file resolves Y31 and Y118 separately, this term belongs on whichever
of them the evidence supports.

The enzyme is read and retained, as in l10_ptpn12: one PTPN12 clears
many substrates in turn, and the clearance rate is that file's,
unchanged, so Cas and paxillin compete for it on equal terms.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_parva_pxn import pxn
from runs.contributions.l01_ptprt import substrate
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_ptpn12 import CasDephosphorylation, active
from runs.contributions.l09_turnover import Access


class PaxillinDephosphorylation(CasDephosphorylation):
    source = (
        "PMID 9497381 and 10085298 give the association and the "
        "direction, no rate. The l10_ptpn12 value unchanged, 0.5/(U T) "
        "at dilute substrate, so one active PTPN12 clears paxillin and "
        "Cas at the same per-encounter rate and the split follows their "
        "amounts."
    )


# Nothing new is declared here. The phospho-paxillin tracer keeps its
# owner, l01_ptprt, and its one policy there (the exits and access
# shares of PaxillinReset); it gained a second consumer here, so its
# own policy was added in that file. Mobile paxillin keeps its owner,
# l01_parva_pxn, and is only added to. Active PTPN12 keeps its owner
# and its existing allocation in l10_ptpn12.
parts: tuple[Component, ...] = (
    PaxillinDephosphorylation(enzyme=active, mobile=substrate, bare=pxn,
                              pi=phosphate_c).named("l01_ptpn12_clears_paxillin"),
)
start: dict[Stock, Quantity] = {}
