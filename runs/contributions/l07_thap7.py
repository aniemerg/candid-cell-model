"""Route a limiting NCOR1 cohort through THAP7 on hypoacetylated H4.

Q9BT49, PMID 15561719. Tail binding, co-IP and tethered reporter
ChIP support H4 acetylation sensitivity and H3 hypoacetylation with
HDAC3 and NCOR1 recruitment. Use free K12 as a proxy for low H4
acetylation and K27 as a representative H3 substrate. Neither residue
is claimed specific. As for NR1D1 assume one competent HDAC3 per
available NCOR1, distinct from SMRT-bound HDAC3. The closed NCOR1
pulse limits catalyst availability and returns intact on dissociation.

At fixed NCOR1 and SUMO-PPARalpha compare THAP7 pulses for KAT5 access,
H3 reader recruitment and PDK4 supply via competing NCOR1 capture.
The latter is an indirect prediction of competition, without assigning
an endogenous THAP7 target from a tethered reporter. Count docked and
active states once in K12 and THAP7 totals and active once in NCOR1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.acetylation import Deacetylation
from runs.contributions.l07_h4 import h4k12_free
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_ppara import ncor
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class ThapContact(NucleosomeContact):
    source = "PMID 15561719. Borrow reader 1/(U T) capture and 2 T mean residence for both contacts."


class ThapErase(Deacetylation):
    source = "PMID 15561719. Borrow NuRD 0.4/(U T) transfer scale for recruited HDAC3."


thap, docked, active = (
    cell.stock(nucleus, key, U) for key in ("free_thap7", "k12_thap7", "k12_thap7_ncor1_hdac3")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (thap, docked, active)}
parts: tuple[Component, ...] = (
    pt.synthesis(thap, 0 * U / T, source="Optional nuclear THAP7 pulse."),
    pt.degradation(thap, 0.1 / T, source="Assume 10 T lifetime while free."),
    ThapContact(reader=thap, free=h4k12_free, bound=docked).named("thap7_h4"),
    ThapContact(reader=docked, free=ncor, bound=active).named("thap7_ncor1"),
    ThapErase(catalyst=active, substrate=acetylated, recovered=unmarked),
    *(RemodelerAccess(pool=s).named(f"thap7_access_{i}") for i, s in enumerate((thap, docked, h4k12_free))),
)
