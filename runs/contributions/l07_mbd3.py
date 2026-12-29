"""Recruit a finite MBD3–NuRD cohort for ATP-dependent occlusion.

CPX-922 Description. In mouse ESCs Mbd3 restoration increased nucleosome
density at active sites (Bornelöv et al., Mol Cell S1097276518304453).
eLife 109280 reports opposite CHD4 contributions across regulatory contexts.
Select only an occlusion-prone cohort. No universal repression or exclusive
MBD3 dependence of CHD4 is inferred.

Offer 0.5 U of targeting capacity to the existing preassembled nuclear
NuRD. Each captured unit is unavailable to PWWP2A and ZGPAT. Retain
its original deacetylation activity with independent ATP use only for
remodeling. The sum of free and targeted NuRD sets the two K27 removal
requests. Only free NuRD is supplied and retired, by l07_pwwp2a.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.acetylation import Deacetylation
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import acetylated, cell, nucleus, nurd, unmarked


class NuRDTargeting(NucleosomeContact):
    source = "CPX-922. Assume 1 T capture at unit inputs and 2 T residence."


class TargetedClosure(Component):
    source = (
        "CPX-922. Borrow the PBAF scale and one ATP equivalent per effective "
        "transition. Assume rapid nucleotide exchange, with nuclear Pi returned."
    )
    enzyme: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    occluded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    remodel = cycle(
        rate=activity * enzyme * accessible * atp,
        per_cycle=[
            spend(1, accessible), spend(1, atp), form(1, occluded), form(1, adp), form(1, pi),
        ],
        publish_extent=True,
    )


sites = cell.stock(nucleus, "mbd3_nurd_docks", U)
targeted = cell.stock(nucleus, "targeted_mbd3_nurd", U)
start: dict[Stock, Quantity] = {sites: 0 * U, targeted: 0 * U}
capture = NuRDTargeting(reader=nurd, free=sites, bound=targeted)
remodeling = TargetedClosure(
    enzyme=targeted, accessible=ac.opened, occluded=ac.closed,
    atp=atp_c, adp=adp_c, pi=phosphate_c,
)
remove = Deacetylation(catalyst=targeted, substrate=acetylated, recovered=unmarked).named("mbd3_erase")
parts: tuple[Component, ...] = (
    capture, remodeling, remove, RemodelerAccess(pool=ac.opened).named("open_chromatin_access"),
)
