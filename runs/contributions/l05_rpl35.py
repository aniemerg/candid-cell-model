"""P42766, PMID 23636399 and 32669547. Count one uL29 per
large subunit. Resolve incorporation on the post-ITS2 RNA cohort
for both A4220 states. As in l04_zcchc4 (PMC6954407), assume no
methylation effect. Assembly order and rapid import are illustrative.
The direct routes retain implicit uL29 supply.

Compare eL31 recruitment and GTPBP4 entry with different free RPL35
inputs. Add each capture extent to the corresponding RNA balance.
Retain one RNA and uL29 per loaded set until joint entry, with mark
identity pooled after capture. Each entry also consumes eL31 and uL15.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l04_zcchc4 as methyl
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Ul29Loading(Component):
    source = "Match uL15 2/(U T) capture and TEX10 joint entry."
    protein: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    el31: Stock = reads_amount(U)
    ul15: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    original = cycle(rate=binding * plain * protein,
                     per_cycle=[move(1, plain, loaded), spend(1, protein)], publish_extent=True)
    modified = cycle(rate=binding * marked * protein,
                     per_cycle=[move(1, marked, loaded), spend(1, protein)], publish_extent=True)
    advance = cycle(rate=methyl.rix.reaction.maturation * loaded * el31 * ul15,
                    per_cycle=[move(1, loaded, particle), spend(1, el31), spend(1, ul15)], publish_extent=True)


free = cell.stock(nucleus, "nuclear_rpl35", U)
loaded = cell.stock(nucleus, "ul29_processed_rna", U)
parts: tuple[Component, ...] = (
    Ul29Loading(protein=free, plain=methyl.rix.processed, marked=methyl.marked, loaded=loaded,
                el31=methyl.l05_rpl31.imported, ul15=methyl.l06_rpl27a.nuclear, particle=methyl.l06_gtpbp4.particle),
    Access(pool=methyl.marked).named("a4220_marked_access"),
    Access(pool=free).named("rpl35_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear arrival."),
    degradation(free, 0.1 / T, source="Match RPL22 free lifetime without mapping hepatocyte hours."),
)
start: dict[Stock, Quantity] = {free: 0 * U, loaded: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_rpl35 = measured_lifetime("RPL35", free)
parts = life_rpl35.renew(parts)
start.update(life_rpl35.start)
