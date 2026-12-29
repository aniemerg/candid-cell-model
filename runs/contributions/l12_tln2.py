"""Q9Y4G6. Anthis et al., doi:10.1038/emboj.2009.287 Table I.
Borrow dimensionless TLN2/TLN1 dissociation constant ratios from
NMR with isolated F3 domains and integrin tails. Select beta1A
(652/490) and beta3 (438/273), excluding muscle beta1D (36/95).
Assume unchanged association and transfer the ratios to release
only. Whole-cell avidity can differ. Total hepatocyte copies do
not determine the open talin pool.

Compare ICAP1 and tenascin capture with fixed open TLN1 and varying
TLN2. Resolve early actin-dependent engagement before further ligand
capture by TLN2-bound receptors. Count one tail and one TLN2 in each
complex. Use the same nondepleting ACTB track proxy as TLN1.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_tenascin import receptor
from runs.contributions.l12_krit1 import TalinAttachment, filament, tail
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TailChoice(Component):
    source = "Allow two unit-input encounters per T for each newly shared pool."
    talin: Stock = reads_amount(U)
    beta3: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(talin, capacity=limit * talin, grant=proportional)
    receptors = share(beta3, capacity=limit * beta3, grant=proportional)


free = cell.stock(cytosol, "available_talin2", U)
one = cell.stock(cytosol, "beta1a_talin2", U)
three = cell.stock(cytosol, "itgav_itgb3_talin2", U)
parts: tuple[Component, ...] = (
    TailChoice(talin=free, beta3=receptor),
    TalinAttachment(tracks=filament, tail=tail, talin=free, attached=one,
                    release=(0.5 * 652 / 490) / T).named("tln2_beta1a"),
    TalinAttachment(tracks=filament, tail=receptor, talin=free, attached=three,
                    release=(0.5 * 438 / 273) / T).named("tln2_beta3"),
)
start: dict[Stock, Quantity] = {free: 0 * U, one: 0 * U, three: 0 * U}
