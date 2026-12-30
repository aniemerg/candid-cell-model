"""JOSD1 releases one ester-linked ubiquitin for ATP-dependent reuse.

R03 Q15040 GO:0004843. PNAS doi:10.1073/pnas.2006947118 shows
reversal of recombinant UBE2J2 automodification in vitro. Select a
singly ester-modified cohort on the cytosolic face of ER membranes.
Separate the active-site thioester from the JOSD1-sensitive ester.
No inference of endogenous occupancy or lysine-chain formation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l09_uba1 import enzyme as uba1, loaded
from runs.contributions.l09_per2 import E2Exchange
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EsterRelease(Component):
    source = (
        "PNAS 2006947118 reports JOSD1 catalytic efficiency on a fluorescent "
        "ester substrate around 3.5e4 per M per second. Borrow only the "
        "dilute second-order law. Assume 1 T clearance at 1 U enzyme, "
        "as UBE2J2 accessibility and the concentration scale are unknown."
    )
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    edited: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * T), nonnegative=True)
    release = cycle(rate=efficiency * enzyme * ester,
                    per_cycle=[spend(1, ester), form(1, edited), form(1, free)],
                    publish_extent=True)


class AutoModification(Component):
    source = (
        "Q8N2K1 and PMC7848729, recombinant automodification in the "
        "presence of E1, Ub and ATP. Treat transfer to an ester as "
        "an effective first-order rearrangement over 1 T matching "
        "unit JOSD1 recovery, without resolving cis versus trans."
    )
    charged: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    transfer = parameter(1 / T, nonnegative=True)
    modify = cycle(rate=transfer * charged,
                   per_cycle=[spend(1, charged), form(1, ester)])


charged = cell.stock(cytosol, "er_face_ube2j2_ub_thioester", U)
enzyme = cell.stock(cytosol, "active_josd1", U)
ester = cell.stock(cytosol, "ube2j2_ub_ester", U)
edited = cell.stock(cytosol, "deesterified_ube2j2", U)
hydrolysis = EsterRelease(enzyme=enzyme, ester=ester, edited=edited, free=ubiquitin)
parts: tuple[Component, ...] = (
    hydrolysis,
    E2Exchange(donor=loaded, acceptor=edited, released=uba1, loaded=charged).named("charge_ube2j2"),
    AutoModification(charged=charged, ester=ester),
    Access(pool=edited).named("free_ube2j2_access"),
    synthesis(edited, 0 * U / T, source="Closed ER UBE2J2 cohort supplied as ester."),
    degradation(edited, 0.1 / T, source="Borrow 10 T idle E2 lifetime, loaded forms protected."),
    synthesis(enzyme, 0.1 * U / T, source="Illustrative supply maintaining 1 U."),
    degradation(enzyme, 0.1 / T, source="Borrow 10 T UBA6 lifetime."),
)
# Ester + edited + charged declines only by idle loss. Released Ub
# now competes for UBA1 reactivation as well as UBA6.
start: dict[Stock, Quantity] = {charged: 0 * U, enzyme: 1 * U, ester: 0.25 * U, edited: 0 * U}


# JOSD1 (UniProt Q15040) supplies the cytosol pool read by EsterRelease.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "JOSD1", enzyme, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
