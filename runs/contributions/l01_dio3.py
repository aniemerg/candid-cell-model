"""Supply intracellular T4 and follow its conversion to reverse T3.

The iodine balance is four per T4, three per reverse T3 plus free iodide
on both sides of CLN7. No downstream hormone signaling inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_txnrd1 import reduced, oxidized
from runs.contributions.l08_cln7 import iodide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class InnerRingRemoval(Component):
    source = (
        "P55073 rows 311299-300 IDA GO:0033798, RHEA:18897. PMID "
        "25002520 mouse Dio3 domain and biochemical work support dimer "
        "activation and thioredoxin-dependent regeneration. Assume human "
        "membrane-associated active dimers accessible from cytosol. "
        "Lump reduction with catalysis, one thioredoxin dithiol per cycle, "
        "omit glutaredoxin and proton exchange. Assume 1/T at unit enzyme "
        "and donor, comparable with other shared thioredoxin demands."
    )
    enzyme: Stock = reads_amount(U)
    hormone: Stock = reads_amount(U)
    reverse: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    iodine: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    deiodinate = cycle(
        rate=activity * enzyme * hormone * donor,
        per_cycle=[spend(1, hormone), spend(1, donor), form(1, reverse),
                   form(1, spent), form(1, iodine)], publish_extent=True,
    )


dio3 = cell.stock(cytosol, "active_dio3_dimer", U)
t4 = cell.stock(cytosol, "thyroxine", U)
rt3 = cell.stock(cytosol, "reverse_triiodothyronine", U)
reaction = InnerRingRemoval(enzyme=dio3, hormone=t4, reverse=rt3, donor=reduced,
                            spent=oxidized, iodine=iodide)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(dio3, 0.05 * U / T, source="Assume effective assembly balancing 1 U active dimers."),
    degradation(dio3, 0.05 / T, source="Assume 20 T functional lifetime."),
)
start: dict[Stock, Quantity] = {dio3: 1 * U, t4: 0 * U, rt3: 0 * U}
