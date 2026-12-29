"""Resolve both heavy-chain contacts upstream of WDR60 loading.

Q8TCX1, PMID 29742051 supports DYNC2H1 association. CPX-26366
specifies two DYNC2LI1 and two heavy chains per dynein-2 variant 8.
Assume reversible cytosolic heterodimers before the two arms join
a matched set of one DYNC2I2 and two DYNLRB2. Leave all WDR60 and
LC8 inputs to their existing routes.

Replace l01_dync2i1.rest with separate inputs. Vary DYNC2LI1 at
fixed DYNC2H1 and compare available LC8 and retrograde IFT-A return.
Each arm counts one of each chain. Count two arms per assembled
set, downstream scaffold and active or retired motor. No new motor
ATPase or cargo supply. Include cumulative free heavy-chain loss
and any resupply in the heavy-chain balance.

Taylor et al. doi:10.1038/ncomms8092 Fig 3a found substantially less
DYNC2H1 in human fibroblasts with reduced DYNC2LI1. Test protection
upon arm assembly as an explanation. The abundance data do not
measure degradation kinetics. Compare assembled sets with free loss
enabled and disabled at the same light-chain input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_dync2i1 import rest
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HeavyChainContact(TransContact):
    source = "Borrow WDR60 1/(U T) capture and 2 T residence."


class MotorArmAssembly(Component):
    source = (
        "Assume irreversible matching at 1 U/T with two U of arms and "
        "one U of residual partners. Normalize by two for paired supply."
    )
    arm: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    combine = cycle(rate=assembly * arm * other / 2,
                    per_cycle=[move(1, other, joined), spend(2, arm)], publish_extent=True)


heavy, light, arm, other = (cell.stock(cytosol, label, U) for label in (
    "v8_available_dync2h1", "v8_available_dync2li1", "v8_dync2h1_dync2li1", "v8_dync2i2_dynlrb2_pair",
))
parts: tuple[Component, ...] = (
    Access(pool=heavy).named("dync2h1_contact_or_loss"),
    synthesis(heavy, 0 * U / T, source="Optional mature heavy-chain supply beyond the pulse."),
    degradation(heavy, 0.25 / T, source="Assume unpaired lifetime 4 T as for free IFT27."),
    HeavyChainContact(receptor=heavy, sites=light, occupied=arm),
    Access(pool=arm).named("dynein2_motor_arm_access"),
    MotorArmAssembly(arm=arm, other=other, joined=rest),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (heavy, light, arm, other)}
