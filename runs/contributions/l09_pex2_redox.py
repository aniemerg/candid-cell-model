"""Peroxide from peroxisomal fat oxidation stabilizes PEX2, which removes ATGL.

P28328, PMID 34903883 (PMC8688145), HEK293T, HepG2 and brown adipocyte
lines. PEX2 is kept low. Hydrogen peroxide or loss of catalase raises it
and slows its turnover, loss of ACOX1 lowers it, and PEX10 and PEX12 do not
respond. Intra- and intermolecular disulfides through cysteines outside
the RING carry this effect and lower PEX2 ubiquitination. PEX2 binds ATGL
(PNPLA2) and builds K48 chains on it at Lys92 for the proteasome. Knockdown
of PEX2 raises ATGL and lipolysis.

Give free PEX2 of l09_pex12 a supply and a fast loss, and add a disulfide
form that is lost more slowly. The peroxide of l05_catalase drives the
conversion. Both forms tag the active droplet ATGL of l05_pnpla2. So acyl-CoA
oxidation by ACOX1 leads, through peroxide and PEX2, to less ATGL and less
acyl-CoA from droplets. PEX2 bound in the PEX5 channel is not counted here.

Compare active ATGL and palmitate release after a peroxisomal acyl-CoA
pulse with catalase on and off, and with the oxidation switched off. Free
PEX2 now starts above zero, so ATGL falls slightly faster by default.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_catalase import peroxide
from runs.contributions.l05_pnpla2 import lipase
from runs.contributions.l05_txnrd1 import oxidized as trx_oxidized, reduced as trx_reduced
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_pex12 import pex2
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DisulfideSwitch(Component):
    source = (
        "PMID 34903883 for cause and effect, no rate. Assume 1/(U T) "
        "oxidation with one peroxide per PEX2 and count all disulfide forms "
        "as one stock in PEX2 units. The reductant is not identified. "
        "Borrow reduced thioredoxin at 0.5/(U T), slower than oxidation at "
        "equal amounts. Peroxisomal peroxide is assumed to reach the "
        "membrane-embedded cysteines."
    )
    plain: Stock = reads_amount(U)
    bridged: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    reductant: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    oxidation = parameter(1 / (U * T), nonnegative=True)
    reduction = parameter(0.5 / (U * T), nonnegative=True)
    close = cycle(rate=oxidation * plain * oxidant,
                  per_cycle=[move(1, plain, bridged), spend(1, oxidant)], publish_extent=True)
    reopen = cycle(rate=reduction * bridged * reductant,
                   per_cycle=[move(1, bridged, plain), move(1, reductant, spent)])


class AtglTagging(Tagging):
    source = (
        "PMID 34903883, K48 chains by PEX2. One charged package stands for "
        "the chain, at the 1/(U² T) of l09_spop. With 0.1 U PEX2 and "
        "1 U donor this adds 0.1/T to the 0.1/T ATGL loss in l05_pnpla2, "
        "which now stands for the routes that do not need PEX2. Equal "
        "activity of both PEX2 forms is assumed."
    )


bridged = cell.stock(cytosol, "peroxisomal_free_pex2_disulfide", U)
tagged = cell.stock(cytosol, "droplet_pnpla2_k48_ub", U)
busy = cell.stock(cytosol, "proteasome_pnpla2", U)
products = cell.stock(cytosol, "pnpla2_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    DisulfideSwitch(plain=pex2, bridged=bridged, oxidant=peroxide, reductant=trx_reduced,
                    spent=trx_oxidized).named("l09_pex2_disulfide_switch"),
    AtglTagging(ligase=pex2, donor=donor, client=lipase, tagged=tagged).named("l09_pex2_tags_atgl"),
    AtglTagging(ligase=bridged, donor=donor, client=lipase,
                tagged=tagged).named("l09_pex2_disulfide_tags_atgl"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("l09_deliver_atgl"),
    Process(bound=busy, free=free, products=products).named("l09_process_atgl"),
    Access(pool=pex2).named("l09_free_pex2_access"),
    Access(pool=bridged).named("l09_pex2_disulfide_access"),
    synthesis(pex2, 0.05 * U / T, source="Assume supply that keeps free PEX2 near 0.1 U."),
    degradation(pex2, 0.5 / T, source="PMID 34903883 calls PEX2 low and unstable. Assume a 2 T lifetime."),
    degradation(bridged, 0.1 / T, source="Assume fivefold slower loss of the disulfide form."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (bridged, tagged, busy, products)}
