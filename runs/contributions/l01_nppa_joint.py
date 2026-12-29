"""R-HSA-2032800 and PMID 9312027, ANF promoter reporter synergy
in heterologous cells. Extend the two singly occupied cardiac states
to one productive pair, excluding CAMTA2 and HAND2 in this limit.
Compare proANP and NPR1 signaling with both factors versus either
alone. Count the pair once in promoter, GATA4 and NKX2-5 totals.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l01_camta2 import bound as nkx_site, factor as nkx
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_hand2 import CofactorCapture, NppaOutput, bound, factor, message
from runs.nuclear_inventory import cell, nucleus


class CardiacCoactivation(CofactorCapture):
    source = ("Either order is assumed. Match HAND2 unit capture and "
              "2 T residence for each partner. Use existing productive "
              "NPPA transcription scale without fitting a fold change.")


joint = cell.stock(nucleus, "nppa_gata4_nkx2_5", U)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=nkx).named("nkx25_access"),
    RemodelerAccess(pool=joint).named("nppa_joint_access"),
    CardiacCoactivation(partner=nkx, scaffold=bound, joint=joint).named("nppa_add_nkx"),
    CardiacCoactivation(partner=factor, scaffold=nkx_site, joint=joint).named("nppa_add_gata"),
    NppaOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=joint, message=message).named("joint_nppa_output"),
)
start: dict[Stock, Quantity] = {joint: 0 * U}
