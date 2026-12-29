"""A conditional erythroid repressor limits the existing HBG1 allocation.

Q13422 IDA 401503/4 support DNA binding. PMC2648246 reports cooperative
Ikaros and GATA-1 repression at human gamma promoters in transgenic
mouse fetal liver. Apply the direction to the HBG1 cohort during a
switching interval. Assume mutually exclusive active and repressed
promoter states, without requiring overlapping DNA binding motifs.
Neither timing nor dependence in other developmental contexts follows.

Compare the l07_nfe4 pulse with and without 1 U IKZF1 at fixed GATA1.
The original 0.01 U promoter is split among free, selector-bound and
repressed states. Only selector-bound weight feeds HBG1 transcripts.
Track the existing gamma translation total. Closed factor cohorts.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_nfe4 import site
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_zgpat import ZipCapture
from runs.nuclear_inventory import cell, nucleus


class GammaRepression(ZipCapture):
    source = (
        "PMC2648246. Borrow the ZGPAT 1 T unit-input assembly and 2 T "
        "residence. Assume one effective GATA1 and Ikaros unit per slot."
    )


ikaros = cell.stock(nucleus, "available_ikzf1", U)
gata1 = cell.stock(nucleus, "available_gata1", U)
repressed = cell.stock(nucleus, "hbg1_ikzf1_gata1", U)
start: dict[Stock, Quantity] = {ikaros: 0 * U, gata1: 1 * U, repressed: 0 * U}
capture = GammaRepression(factor=ikaros, partner=gata1, available=site, occupied=repressed)
parts: tuple[Component, ...] = (capture, RemodelerAccess(pool=site).named("hbg1_promoter_access"))
