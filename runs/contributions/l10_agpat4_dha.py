"""R-HSA-75885, AGPAT4 member. DHA-CoA as the second chain of ER PA.

Compare AGPAT3 delivery of DHA from l10_delta4 and the arachidonoyl
second chain of l10_stearoyl_lpa with and without the AGPAT4 cohort.
AGPAT4 now draws on the same cytosol-facing DHA-CoA as AGPAT3 and on
the same 1-stearoyl LPA as its own 20:4 branch. One DHA-CoA and one
1-stearoyl LPA give one 18:0/22:6 PA and one CoA. The species is
counted by this transfer's extent, then mixes with ER PA for lipin.
Other AGPAT members of the event are in l03_gpat3, l07_chrebp_agpat1
and l10_delta4. Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_naa80 import coa
from runs.contributions.l10_ctdnep1 import pa
from runs.contributions.l10_delta4 import dha
from runs.contributions.l10_stearoyl_lpa import lpa
from runs.contributions.l11_agpat4 import PolyunsaturatedAcylation, active


class DocosahexaenoylCompletion(PolyunsaturatedAcylation):
    source = (
        "Reactome R-HSA-75885, Q9NRZ5, RHEA:19709. Eto et al. 2014 BBRC "
        "443:718 (PMID 24333445): mouse LPAAT4 prefers polyunsaturated "
        "acyl-CoA, especially 22:6-CoA. Knockdown in Neuro 2A lowered "
        "LPAAT activity with 22:6-CoA and 18:0-22:6 PC. Assume the human "
        "ER enzyme and the 1-stearoyl acceptor of that species. "
        "Borrowed: the dilute mass-action form and 1/(U² T) scale of "
        "l11_agpat4. Assumed: twice that coefficient to carry the "
        "reported donor order. The paper's abstract gives no ratio. "
        "No saturation or exclusion between the two donors on AGPAT4."
    )


completion = DocosahexaenoylCompletion(
    active=active, donor=dha, acceptor=lpa, product=pa, released=coa,
    activity=2 / (U * U * T),
).named("l10_agpat4_dha_180")
# AGPAT4 supply and loss stay in l11_agpat4. The DHA-CoA and 1-stearoyl LPA
# policies are with their owners, l10_delta4 and l10_stearoyl_lpa.
parts: tuple[Component, ...] = (completion,)
start: dict[Stock, Quantity] = {}
