"""ICMT methyl esters decide whether processed RAS reaches the membrane.

R-HSA-9647977, preceded by R-HSA-9647978 and R-HSA-9647999. The
enzyme is ER ICMT (O60725) acting on the farnesylcysteine left when
RCE1 removes the last three residues of farnesylated pro-RAS. One
S-adenosylmethionine gives one methyl ester and one
S-adenosylhomocysteine. PMID 14660603 and PMID 15659645 (cultured
mammalian cells with Icmt or Rce1 disrupted) found RAS mislocalized
from the plasma membrane without these steps. No rate was measured
for RAS. Reuse the l01_icmt rate law, whose constants came from a
small-molecule substrate of recombinant human ICMT.

Follow HRAS and KRAS as two finite precursor pulses through the
existing FNTA:FNTB, RCE1 and ICMT stocks, as for lamin B1. NRAS and
KRAS4A are left out, unknown and not zero. Only the methyl ester
leaves the ER, which is the step that distinguishes the changed
form. Delivery of HRAS lumps Golgi palmitoylation and vesicle
traffic without charging palmitoyl-CoA, at an assumed 1 T. KRAS,
read as 4B, mostly travels on PDE6D with ARL2-GTP release in
l11_kras_pde6d. Its lumped transit here keeps an assumed 0.2/T
carrier-independent residual. The
GDP on arriving RAS is not debited. Each ICMT client saturates the
enzyme on its own, which holds while acceptors stay far below the
2.1 U midpoint.

Compare SAM and SAH at a matched pro-RAS pulse. Follow cleaved,
unmethylated RAS held at the ER against membrane RAS-GDP offered to
SOS1, and RAS-GTP offered to RASA1 and RAF1. FPP is shared with
FDFT1, GGPS1 and lamin B1. SAM is shared with PEMT. Each chain keeps
one C15 group, releases one PPi and one tripeptide, and carries one
methyl group. No supply or loss of RAS is added. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l01_icmt as icmt, l05_kras as k, l06_hras as h, l12_fntb as ft, l12_lmnb1 as lam
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RasPrenylation(ft.CargoPrenylation):
    source = "R-HSA-9647978. Borrow dilute FNTA:FNTB transfer at 1/(U² T), one C15 per CAAX cysteine."


class RasCleavage(lam.LaminCleavage):
    source = "R-HSA-9647999. Borrow lamin B1 RCE1 cleavage at 1/(U T), water buffered."


class RasDelivery(Component):
    source = (
        "R-HSA-9647980 and R-HSA-9649732. Assume 1 T mean transit of the "
        "methyl ester from the ER face to the membrane GDP pool."
    )
    ester: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    deliver = flow(source=ester, target=membrane, rate=transit * ester, publish_total=True)


fragment = cell.stock(cytosol, "ras_caax_tripeptides", U)
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {fragment: 0 * U}
esters: dict[str, Stock] = {}
for label, membrane, transit in (("hras", h.off, 1 / T), ("kras", k.off, 0.2 / T)):
    precursor, lipidated, cleaved, ester = states = tuple(
        cell.stock(cytosol, key.format(label), U) for key in (
            "pro_{}", "farnesylated_pro_{}", "er_cleaved_farnesyl_{}", "er_farnesyl_{}_methyl_ester",
        )
    )
    start.update({s: 0 * U for s in states})
    esters[label] = ester
    parts += (
        RasPrenylation(enzyme=ft.active, precursor=precursor, lipid=ft.fpp, mature=lipidated,
                       ppi=ft.ppi).named("l07_" + label + "_farnesylation"),
        RasCleavage(enzyme=lam.rce1, lipidated=lipidated, cleaved=cleaved,
                    fragment=fragment).named("l07_" + label + "_rce1_cleavage"),
        icmt.TerminalEsterification(enzyme=icmt.active, acceptor=cleaved, ester=ester, donor=icmt.sam,
                                    spent=icmt.sah).named("l07_" + label + "_icmt_esterification"),
        RasDelivery(ester=ester, membrane=membrane,
                    transit=transit).named("l07_" + label + "_membrane_delivery"),
    )
# Residual transit here and PDE6D capture in l11_kras_pde6d both draw on the KRAS methyl ester.
parts += (Access(pool=esters["kras"]).named("l07_kras_methyl_ester_access"),)
