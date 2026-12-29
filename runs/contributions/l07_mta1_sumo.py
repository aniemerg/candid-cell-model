"""Route modified MTA1 to a repressive pS2/TFF1 state.

R-HSA-3465545. PMID 21965678 (MCF-7 pS2 chromatin) supports enhanced
HDAC2 recruitment and repression by SUMOylated, SIM-intact MTA1.
Model only that increment, with basal MTA1-HDAC2 assembly left in
l07_nurd_core. Approximate repression as temporary exclusion of productive
p300 recruitment on an ESR1 footprint, without asserting direct binding
to ESR1 or measuring histone chemistry. No effect without receptor loading.

At equal available MTA1 compare TFF1 RNA and new NuRD core assembly
with and without charged SUMO2/3. Each held promoter contains one
receptor dimer, one HDAC2, one MTA1 and one tag. Dissociate before
editing so that each paralog returns to its own pool.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_esr1 import bound
from runs.contributions.l07_nurd_core import MtaPair, hdac2, mta1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sp3_sumo import Sp3Editing
from runs.contributions.l09_pias4 import active as pias4
from runs.contributions.l10_nr5a1 import pias3
from runs.contributions.l10_pias1 import ReceptorLicensing, pias1
from runs.contributions import l10_sumo2, l10_sumo3
from runs.nuclear_inventory import cell, nucleus


class MtaTag(ReceptorLicensing):
    source = (
        "R-HSA-3465545. One K509 tag, alternate PIAS1/3/4 catalysts. "
        "Assume equal transfer at the ESR1 scale of 1/(U² T)."
    )


class MtaEdit(Sp3Editing):
    source = "Borrow SP3 SUMO2/3 editing at 1/(U T) with SENP6 as proxy."


class MtaDock(MtaPair):
    source = "Assume reversible 1/(U T) capture and 2 T residence for both contacts."


parts: tuple[Component, ...] = (
    RemodelerAccess(pool=mta1).named("mta1_free_access"),
    RemodelerAccess(pool=bound).named("tff1_esr1_access"),
)
start: dict[Stock, Quantity] = {}
for label, tag in (("sumo2", l10_sumo2), ("sumo3", l10_sumo3)):
    marked, pair, held = (
        cell.stock(nucleus, f"{label}_{s}", U)
        for s in ("k509_mta1", "mta1_hdac2", "mta1_hdac2_tff1_esr1")
    )
    start.update({s: 0 * U for s in (marked, pair, held)})
    parts += (
        *(MtaTag(ligase=e, precursor=mta1, productive=marked, loaded=tag.charged,
                 spent=tag.free).named(f"mta1_{label}_pias{i}")
          for i, e in ((1, pias1), (3, pias3), (4, pias4))),
        MtaEdit(tagged=marked, plain=mta1, sumo=tag.mature,
                protease=tag.senp6).named(f"mta1_{label}_recovery"),
        MtaDock(reader=marked, free=hdac2, bound=pair).named(f"mta1_{label}_hdac2"),
        MtaDock(reader=pair, free=bound, bound=held).named(f"mta1_{label}_tff1"),
        RemodelerAccess(pool=marked).named(f"mta1_{label}_access"),
        RemodelerAccess(pool=pair).named(f"mta1_{label}_pair_access"),
    )
