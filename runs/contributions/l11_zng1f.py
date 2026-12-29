"""Cytosolic METAP1 maturation competes with lysosomal zinc storage.

Q4V339 row 850455 (IBA). Use the ZNG1 family mechanism of PMID 35584702
as a hypothesis for ZNG1F. No membrane recruitment assigned. One missing
catalytic zinc is tracked per recipient, with structural metals implicit.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l08_zinc import mobile
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ZincInsertion(Component):
    source = (
        "UniProt Q4V339 Function by similarity. Require hydrolysis for "
        "metal insertion and fresh GTP for release of active enzyme. "
        "Assume a preloaded GTP-bound chaperone pulse. One U zinc and "
        "one bound GTP per conversion, water and proton buffering implicit. "
        "Take one T per step at unit amounts, comparable to ZnT4 access. "
        "Keep loaded client bound until nucleotide exchange."
    )
    available: Stock = reads_amount(U)
    zinc: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    insertion = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(available, capacity=ceiling * available, grant=proportional)
    capture = cycle(
        rate=binding * available * zinc,
        per_cycle=[move(1, available, loaded), spend(1, zinc)],
    )
    transfer = cycle(
        rate=insertion * loaded * apo,
        per_cycle=[move(1, loaded, docked), spend(1, apo), form(1, pi)],
    )
    release = cycle(
        rate=exchange * donor * docked,
        per_cycle=[move(1, docked, available), form(1, product), move(1, donor, displaced)],
        publish_extent=True,
    )


free = cell.stock(cytosol, "zng1f_gtp", U)
loaded = cell.stock(cytosol, "zinc_zng1f_gtp", U)
apo = cell.stock(cytosol, "metap1_missing_zinc", U)
bound = cell.stock(cytosol, "metap1_zng1f_gdp", U)
active = cell.stock(cytosol, "zinc_loaded_metap1", U)
maturation = ZincInsertion(
    available=free, zinc=mobile, loaded=loaded, apo=apo, docked=bound,
    product=active, donor=gtp, displaced=gdp, pi=phosphate_c,
)
# Optional simultaneous pulse of free chaperone and zinc-deficient client.
# Only free chaperone retires with bound GTP. METAP1 stays within the cohort.
supply = synthesis(free, 0 * U / T, source="No new preloaded chaperone during the pulse.")
loss = degradation(free, 0.05 / T, source="Assume slow 20 T turnover of unoccupied ZNG1F.")
parts: tuple[Component, ...] = (maturation, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, loaded, apo, bound, active)}
