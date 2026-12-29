"""R-HSA-3780997. PTG occupies active hepatic GYS2 sets on the granule.

In the optional hepatic cohort vary free PPP1R3C at fixed GYS2 and
compare GYS2 left for GYG2 sequestration and AMPK marking, PTG left for
PP1 recruitment and the GYG1 granule, and malin-laforin tagging of bound
PTG. Free PTG is the partner that runs short, because GYS1 granules,
the GYG1 primer and PP1 draw on the same pool. An occupied set keeps
extending glycogen and making the rare phosphoglucose, but is out of
reach of GYG2 capture and AMPK until PTG leaves or is tagged. Count the
bound state as one PTG and one GYS2 set. This mirrors l10_ptg_gys1.
Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_ptg_gyg1 import (
    GranulePTGCapture, GranulePTGTransfer, donor, ligase, ptg, tagged,
)
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_glucan_phosphate import marked, ump
from runs.contributions.l10_glycogen import GlycogenExtension, glycogen, udp, udp_glucose
from runs.contributions.l10_gys2_phosphoglucan import HepaticGlucanSideReaction
from runs.contributions.l10_hepatic import gys2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HepaticPTGCapture(GranulePTGCapture):
    source = (
        "Reactome R-HSA-3780997, Q9UQK1 with P54840 and O15488. Worby "
        "et al. 2008 (PMID 18070875): PTG is a scaffold that binds "
        "glycogen, glycogen synthase, PP1 and laforin. Shown for the "
        "PTG scaffold in cultured cells, not for the GYS2 isoform. "
        "Borrowed: the l09_ptg_gyg1 1 T encounter at unit PTG and 2 T "
        "residence. Assumed: one effective PTG site per GYS2 set and "
        "no direct allosteric effect."
    )


class HepaticPTGTransfer(GranulePTGTransfer):
    source = (
        "PMID 18070875, malin ubiquitinates PTG in a laforin-dependent "
        "manner. Borrowed: the soluble PTG transfer 1/(U² T) with one "
        "donor package. The GYS2 set is released intact."
    )


class HepaticGranuleExtension(GlycogenExtension):
    source = (
        "Assume the unchanged 0.5/(U T) dilute activity of l10_hepatic "
        "while PTG is bound, as l10_ptg_gys1 does for GYS1."
    )


held = cell.stock(cytosol, "ptg_gys2_sets_active", U)
parts: tuple[Component, ...] = (
    Access(pool=held).named("l10_ptg_gys2_access"),
    HepaticPTGCapture(inhibitor=ptg, partner=gys2, bound=held).named("l10_ptg_gys2_capture"),
    HepaticPTGTransfer(enzyme=ligase, held=held, granule=gys2, donor=donor,
                       tagged=tagged).named("l10_ptg_gys2_tag"),
    HepaticGranuleExtension(active=held, donor=udp_glucose, residues=glycogen,
                            released=udp).named("l10_ptg_gys2_extension"),
    HepaticGlucanSideReaction(enzyme=held, donor=udp_glucose, product=marked,
                              released=ump).named("l10_ptg_gys2_glucan_phosphate"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
