"""Human-GEM 2.2.0 MAR03081 (CC BY 4.0), P09110 RHEA:18163.
Follow the chain-resolved C24 output of l06_c26 through the
3-oxopalmitoyl split. Keep the unspecified ACOX1 pulse separate.
At fixed C24 compare C14 arrival and acetyl supply to CRAT across
ACOT8 inputs. Five completed turns give C14 plus five acetyl units,
five peroxide and five NADH. Each hydrolysis retains chain length
and releases one CoA instead of using one in further thiolysis.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_c26 import c24, px, turn
from runs.contributions.l12_acot8 import ThioesterHydrolysis, active
from runs.nuclear_inventory import cell


class ChainRelease(ThioesterHydrolysis):
    source = (
        "O14734 PMIDs 9153233 and 9299485, with mouse PTE-2 "
        "feedback direction from PMID 11673457. Select C14 through "
        "C20 here. Assume the same dilute 1/(U T) hydrolysis and "
        "1 U CoA feedback midpoint as the unspecified pulse. "
        "Water and protons buffered. No implicit export."
    )


# Continue using the C26 module's straight-chain assumptions (PMID
# 1679347) in each turn. Longer substrate rates remain uncalibrated.
chains = {24: c24}
acids = {}
intermediates = {}
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for size, ester, acid in (
    (22, "docosanoyl_coa", None),
    (20, "eicosanoyl_coa", "eicosanoate"),
    (18, "stearoyl_coa", "stearate"),
    (16, "palmitoyl_coa", "palmitate"),
    (14, "myristoyl_coa", "myristate"),
):
    chains[size] = cell.stock(px.peroxisome, ester, U)
    steps, intermediates[size + 2] = turn(size + 2, chains[size + 2], chains[size])
    parts += steps
    start.update({s: 0 * U for s in (chains[size], *intermediates[size + 2])})
    if acid is not None:
        acids[size] = cell.stock(px.peroxisome, acid, U)
        start[acids[size]] = 0 * U
        parts += (ChainRelease(enzyme=active, substrate=chains[size], acid=acids[size],
                               coa=px.coa).named(f"acot8_px_c{size}"),)
