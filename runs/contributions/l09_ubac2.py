"""Nonproteolytic recruitment at the ER and lipid-droplet boundary.

Q8NBM4 row 899136 is a phylogenetic activity inference. Row 549901
IDA and PMID 23297223 instead support the ER rhomboid pseudoprotease
UBAC2 retaining UBXD8. In mammalian cells droplet UBXD8 recruits VCP
and disrupts ATGL coactivation. Preserve intact PNPLA2 by routing it to
the existing resting pool, with ABHD5-dependent recovery in l03_abhd5.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_abhd5 import resting
from runs.contributions.l05_pnpla2 import lipase
from runs.contributions.l09_vcp import motor
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DropletPartition(Component):
    source = (
        "PMID 23297223. Assume rapid partition of unretained UBXD8 to "
        "droplets, one site per adaptor and 2 T residence. Approximate "
        "VCP engagement and return as rapid exchange, ascribing one ATP "
        "budget unit to each disassembly. At unit inputs match the "
        "illustrative 0.5/T background relaxation scale in l03_abhd5."
    )
    sites: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    remodeling = parameter(0.5 / (U * U * U * T), nonnegative=True)
    capture = cycle(
        rate=binding * sites * mobile,
        per_cycle=[spend(1, sites), spend(1, mobile), form(1, held)],
    )
    escape = cycle(
        rate=release * held,
        per_cycle=[spend(1, held), form(1, sites), form(1, mobile)],
    )
    disengage = cycle(
        rate=remodeling * motor * mobile * active * atp,
        per_cycle=[spend(1, active), spend(1, atp), form(1, resting), form(1, adp)],
        publish_extent=True,
    )


sites = cell.stock(cytosol, "er_ubac2_sites", U)
mobile = cell.stock(cytosol, "droplet_accessible_ubxd8", U)
held = cell.stock(cytosol, "er_retained_ubxd8", U)
partition = DropletPartition(sites=sites, mobile=mobile, held=held, motor=motor,
                             active=lipase, resting=resting, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (partition,)
# Pulse the mobile cohort with or without retention sites. Both are stable
# over this interval. VCP and lipase turnover remain with their original owners.
start: dict[Stock, Quantity] = {sites: 0 * U, mobile: 0 * U, held: 0 * U}
