"""CHD3 completes a remodeling arm on the newly assembled NuRD cohort.

Q12873 RHEA:13065 and PMID 28977666 support separate CHD3 and CHD4
motor complexes. Resolve one CHD3 per MBD3:GATAD2A bridge here.
CDK2AP availability and other targeting partners are implicit. Assume
overlap with the occlusion-prone l07_mbd3 sites. Nucleosome movement
need not cause closure in other contexts. Retain K27 removal activity
in both assembled states as in the original new-core cohort.

Compare 0 and 0.5 U free motor at fixed MBD3, GATAD2A, core and
0.5 U sites. Each assembled unit counts against all four inventories.
Only localized units additionally reserve one targeting site. Follow
ATP consumption, competition with preassembled NuRD, and open sites
available to the Pol II loading step.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs import expression_sources
from runs.acetylation import Deacetylation
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_mbd3 import NuRDTargeting, TargetedClosure, sites
from runs.contributions.l07_nurd_bridge import bridged
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class ChdMotorBinding(NucleosomeContact):
    source = "PMID 28977666. Borrow 1/(U T) capture and 2 T dwell from NuRD bridge assembly."


class Chd3Closure(TargetedClosure):
    source = (
        "Q12873. Borrow the MBD3 remodeling rate 0.4/(U² T) and one "
        "ATP per effective transition. Use shared adenylates and Pi."
    )


motor = cell.stock(nucleus, "free_chd3", U)
assembled = cell.stock(nucleus, "chd3_mbd3_gatad2a_nurd", U)
localized = cell.stock(nucleus, "localized_chd3_nurd", U)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in (motor, assembled, localized)}
assembly = ChdMotorBinding(reader=motor, free=bridged["mbd3_a"], bound=assembled)
binding = NuRDTargeting(reader=assembled, free=sites, bound=localized).named("chd3_recruitment")
remodeling = Chd3Closure(
    enzyme=localized, accessible=ac.opened, occluded=ac.closed,
    atp=atp_c, adp=adp_c, pi=phosphate_c,
)
parts: tuple[Component, ...] = (
    assembly, binding, remodeling,
    RemodelerAccess(pool=motor).named("chd3_access"),
    RemodelerAccess(pool=assembled).named("chd3_nurd_access"),
    RemodelerAccess(pool=sites).named("mbd3_sites_access"),
    pt.synthesis(motor, 0 * U / T, source="Optional imported nuclear CHD3."),
    pt.degradation(motor, 0.05 / T, source="Borrow 20 T free GBAF motor lifetime."),
    *(Deacetylation(catalyst=state, substrate=acetylated, recovered=unmarked).named(
        "chd3_erase_" + label
    ) for state, label in ((assembled, "assembled"), (localized, "localized"))),
)


# CHD3 (UniProt Q12873, RHEA:13065) supplies the nucleus pool read by ChdMotorBinding.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "CHD3", motor, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
