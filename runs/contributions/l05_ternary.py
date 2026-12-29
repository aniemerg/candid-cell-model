"""R-HSA-72669, PMID 1104615. Basal association of one Met-tRNAi
with the assembled GTP-loaded eIF2 trimer, including EIF2S3.
Use the existing t6A-bearing initiator and the same product as
ABCF1-assisted loading. No second GTP binding, hydrolysis or release.
The ABCF1 module already handles unassisted dissociation, commitment
and carrier recycling, including when helper abundance is zero.

Compare positive MARS1 output at limiting eIF2 with ABCF1 absent.
Disable the implicit eIF2 route in l05_bhmt2 for this comparison.
Follow MAP1B starts and competing recovery of 40S capacity. Include
the ternary state in both initiator and eIF2 balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l06_abcf1 as assisted


class BasalTernary(Component):
    source = (
        "Assume basal encounter at one quarter of the ABCF1-assisted "
        "unit-helper rate. No conversion of hepatocyte half-lives."
    )
    ready: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    binding = parameter(0.25 / (U * T), nonnegative=True)
    load = cycle(rate=binding * ready * charged,
                 per_cycle=[move(1, ready, ternary), spend(1, charged)], publish_extent=True)


route = BasalTernary(ready=assisted.fx.ready, charged=assisted.charging.charged, ternary=assisted.loaded)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
