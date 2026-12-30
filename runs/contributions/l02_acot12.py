"""Cytosolic ACOT12 competes with nascent chain acetylation.

R03 Q8WYK0 rows 580235-6, RHEA:20289 and experimental activity.
PMC4148856 human ACOT12 assays with 10 mM regulatory nucleotides
motivate ATP activation and ADP inhibition. Use only their direction.
Assume rapid binding with negligible sequestration, buffered water
and protons. Neither nucleotide is spent by hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa, donor
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcetylHydrolase(Component):
    source = (
        "Assume mutually exclusive nucleotide occupancy with a common 1 U "
        "half scale near initial ATP. Weight empty, ATP and ADP states 1, 2 "
        "and 0. Match NAA50 basal demand at unit acceptor and catalyst."
    )
    enzyme: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    scale = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(0.3 / (U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # ACOT12 Q8WYK0, human apparent Km 150 uM for acetyl-CoA, PMID 16951743.
    # Assume 100 micromolar per U for acetyl_coa. Retain the original low-substrate slope.
    apparent_acot12_acetyl = parameter(1.5 * U, within=(1e-8, 100000))
    hydrolysis = cycle(
        rate=(activity * enzyme * acetyl * (scale + 2 * atp) / (scale + atp + adp))
                 * apparent_acot12_acetyl / (apparent_acot12_acetyl + acetyl),
        per_cycle=[move(1, acetyl, free), form(1, acetate)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_acot12", U)
route = AcetylHydrolase(enzyme=active, acetyl=donor, free=coa, acetate=acetate, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume balanced assembly at 1 U."),
    degradation(active, 0.05 / T, source="Illustrative 20 T residence longer than donor pulse."),
)
# Compare NatA extent with activity set to zero at equal chain input.
# Each hydrolysis returns one CoA and transfers one acetyl unit to acetate.
start: dict[Stock, Quantity] = {active: 1 * U}
