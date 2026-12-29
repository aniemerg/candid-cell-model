"""Sp1-tethered progesterone receptor can supply PUM1-sensitive RNA.

P06401, PMIDs 17015480 and 15899840. Human mammary reporter and
expression studies support TRERF1-dependent progesterone induction
at proximal Sp1 elements of CDKN1B. Select an optional responsive
epithelial state. Assume one Sp1 footprint captures one liganded
dimer then one TRERF1, without assigning direct receptor-DNA binding.
Only model the induced fraction with rapid processing and export.

At 0.001 U responsive sites vary TRERF1 with equal receptor and
PUM1. Follow receptor availability for FKBP5, CDKN1B translation
and p27 turnover. Include one Sp1 from priming onward and a dimer
in both recruited states. Only the productive site reserves TRERF1.
Use existing closed receptor and coactivator pulses.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l04_pgr_jab1 import receptor
from runs.contributions.l04_pum1 import message
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sp1 import sp1
from runs.contributions.l07_trerf1 import Coactivation, trerf1
from runs.nuclear_inventory import cell, nucleus


class P27Contact(Coactivation):
    source = "PMID 17015480. Match CYP11A1 TRERF1 association 1/(U T), 2 T mean residence."


class P27Induction(MNTTemplate):
    source = "PMID 17015480. Borrow MNT promoter weight per fully occupied site."


site, primed, recruited, active = states = tuple(cell.stock(nucleus, "cdkn1b_" + k, U) for k in (
    "sp1_site", "sp1", "sp1_pgr", "sp1_pgr_trerf1",
))
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
parts: tuple[Component, ...] = (
    PromoterBinding(free=sp1, vacant=site, bound=primed, opened=ac.opened, closed=ac.closed).named("p27_sp1"),
    P27Contact(reader=receptor, free=primed, bound=recruited).named("p27_pgr"),
    P27Contact(reader=trerf1, free=recruited, bound=active).named("p27_trerf1"),
    P27Induction(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=active, message=message),
    *(RemodelerAccess(pool=s).named(f"pgr_p27_access_{i}") for i, s in enumerate((primed, recruited, trerf1))),
)
