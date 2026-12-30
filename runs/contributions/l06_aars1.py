"""A cytosolic alanine requirement upstream of Q-sensitive decoding.

Compare 0.05 and 0.5 U free tRNA-Ala with 0.5 U of the original free
ribosomes moved into waiting. A finite alanine pulse also fuels LAT2
exchange. Each incorporation transfers one alanine into the nascent
chain and returns its tRNA. Count incorporated residues via extent.
The alanine requirement applies to this optional cohort only.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs import expression_sources
from runs.contributions import l06_queuine as q, l11_lat2 as lat
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlaCharging(Component):
    source = (
        "R03 P49588 rows 284731 (ligase IDA) and 284770 (cytosol IDA). "
        "UniProt P49588 catalytic activity EC 6.1.1.7 and PMID 27622773 "
        "support pooling activation and transfer into one ATP-to-AMP step. "
        "Assume low substrate occupancy and 1/T fractional charging at "
        "1 U each of enzyme, ATP and alanine. Share alanine with LAT2 "
        "proportionally above a synthetic 2/T mobilization limit."
    )
    active: Stock = reads_amount(U)
    alanine: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    sharing = share(alanine, capacity=ceiling * alanine, grant=proportional)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    charge = cycle(
        rate=activity * active * alanine * free * atp,
        per_cycle=[spend(1, alanine), spend(1, free), spend(1, atp),
                   form(1, charged), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


class AlaElongation(Component):
    source = (
        "P49588 GO:0006419. Assume a single limiting alanine demand, "
        "buffered elongation factors and GTP. Pool transfer and movement "
        "to the existing Q-sensitive stage. Set 1/T transit at 0.5 U "
        "charged carrier, matching the generic translation timescale."
    )
    waiting: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    use = parameter(2 / (U * T), nonnegative=True)
    incorporate = cycle(
        rate=use * waiting * charged,
        per_cycle=[spend(1, waiting), spend(1, charged), form(1, free), form(1, engaged)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_aars1", U)
free = cell.stock(cytosol, "free_trna_ala", U)
charged = cell.stock(cytosol, "alanyl_trna", U)
waiting = cell.stock(cytosol, "alanine_waiting_80s", U)
charging = AlaCharging(
    active=active, alanine=lat.alanine, free=free, charged=charged, atp=atp_c, amp=amp, ppi=ppi,
)
elongation = AlaElongation(waiting=waiting, charged=charged, free=free, engaged=q.engaged)
# Newly supplied AARS1 must acquire Zn(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_aars1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as aars1_location
from runs.nuclear_inventory import cell as aars1_inventory
from runs.contributions.l09_turnover import Access as aars1_access
aars1_unloaded = aars1_inventory.stock(aars1_location, "aars1_unloaded", U)
aars1_retirement = 0.05 / T

supply = synthesis(aars1_unloaded, 0.05 * U / T, source="Balance assumed slow AARS1 replacement.")
loss = degradation(aars1_unloaded, aars1_retirement, source="Borrow illustrative eEF2 turnover, 20 T mean life.")
parts: tuple[Component, ...] = (charging, elongation, supply, loss)
# Synthetic enzyme reference. No pulse or accumulated coproducts at entry.
start: dict[Stock, Quantity] = {
    active: 1 * U, free: 0 * U, charged: 0 * U, waiting: 0 * U,
}


# AARS1 (UniProt P49588, RHEA:12540) supplies the cytosol pool read by AlaCharging.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "AARS1", aars1_unloaded, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
start[aars1_unloaded] = 0 * U
parts = (*parts,
    aars1_access(pool=aars1_unloaded).named("bl_aars1_unloaded_access"),
    aars1_access(pool=active).named("bl_aars1_competent_access"),
)
