"""Can native RUNX1T1 help ZBTB16 exclude a productive MYC footprint?

Q06455, PMID 10688654. Native ETO associates with PLZF and its
corepressor-binding region is required for enhanced reporter repression.
PMC309637 supports PLZF recognition and repression at human MYC.
Use an optional coexpression context. Specific joint recruitment of
NCOR1 and ETO to MYC is a hypothesis. Model only the ETO-dependent
fraction, without requiring ETO for all PLZF repression. Use one
functional unit of each partner, leaving oligomerization unresolved.

Vary ETO at matched PLZF, available NCOR1, MYC slots and activator.
The repressor competes for transcription allocation, without implying
overlap of individual DNA contacts. Follow existing MYC message and
ribosome demand. Count one slot in the blocked state, one NCOR1 in
each trimer, and one ETO and PLZF from paired state onward. Keep this
competition independent of pooled histone acetylation.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_ppara import ncor
from runs.contributions.l12_ncoa5 import vacant
from runs.nuclear_inventory import cell, nucleus


class EtoContact(NucleosomeContact):
    source = "PMID 10688654. Assume successive contacts at 1/(U T) and 2 T mean residence."


class PlzfSite(PromoterBinding):
    source = "PMC309637. Borrow open fraction and 1/(U T) capture, 2 T occupied interval."


eto, plzf, pair, trimer, blocked = states = tuple(
    cell.stock(nucleus, k, U) for k in
    ("free_runx1t1", "free_zbtb16", "eto_plzf", "eto_plzf_ncor1", "myc_eto_plzf_ncor1")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
parts: tuple[Component, ...] = (
    EtoContact(reader=eto, free=plzf, bound=pair).named("eto_plzf_pairing"),
    EtoContact(reader=pair, free=ncor, bound=trimer).named("eto_ncor1_contact"),
    PlzfSite(free=trimer, vacant=vacant, bound=blocked, opened=ac.opened, closed=ac.closed),
    *(RemodelerAccess(pool=s).named(f"eto_access_{i}") for i, s in enumerate(states[:-1])),
    *(rule for s in (eto, plzf) for rule in (
        pt.synthesis(s, 0 * U / T, source="Optional free nuclear coexpression pulse."),
        pt.degradation(s, 0.1 / T, source="Assume 10 T free lifetime, protected complexes."),
    )),
)
