"""R-HSA-5668932 labels T19. Its primary source PMID 10047984
maps gamma-PAK transfer exclusively to mature Ser19 (MYL12B S20),
excluding mature Thr18 by phosphopeptide mapping and substitution.
Use that site, consistent with R-HSA-3928640. Endothelial myosin
gave 0.85 +/- 0.02 phosphate/RLC and Km 12 micromolar. No molar
mapping to U. Keep the second transfer with MLCK.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_pak3 import PakEngagement, rac, gtp
from runs.contributions.l01_s100p import tail
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_mylk_mrlc import single
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Pak2Activation(PakEngagement):
    source = (
        "UniProt Q13177. Use kinase-chain equivalents with rapid "
        "dimer opening and Thr402 as representative activation mark. "
        "Borrow PAK3 unit encounter and activation in 1 T and 2 T "
        "escape, returning the GTP-loaded switch. Short pulse before reset."
    )


class LightChainTransfer(Component):
    source = (
        "Borrow MLCK first-site unit-input rate 1/T in the dilute "
        "regime, independent of CaM. Both routes supply the same "
        "motor and MYPT1 substrate. Keep active kinase after transfer."
    )
    enzyme: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    modify = cycle(rate=activity * enzyme * head * atp,
                   per_cycle=[move(1, head, marked), move(1, atp, adp)], publish_extent=True)


free, active, rac_bound, cdc_bound = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_pak2", "pak2_pt402", "rac1_gtp_pak2", "cdc42_gtp_pak2",
))
parts: tuple[Component, ...] = (
    Pak2Activation(kinase=free, switch=rac, occupied=rac_bound, active=active,
                   atp=atp_c, adp=adp_c).named("rac1_pak2"),
    Pak2Activation(kinase=free, switch=gtp, occupied=cdc_bound, active=active,
                   atp=atp_c, adp=adp_c).named("cdc42_pak2"),
    Access(pool=free).named("pak2_free_access"),
    LightChainTransfer(enzyme=active, head=tail, marked=single, atp=atp_c, adp=adp_c),
    synthesis(free, 0 * U / T, source="Optional intact PAK2 supply."),
    degradation(free, 0.1 / T, source="Borrow PAK3 free lifetime of 10 T."),
)
# Compare myosin ATP demand under low calcium across RAC1-GTP
# inputs. Count activation and substrate phosphate separately.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
