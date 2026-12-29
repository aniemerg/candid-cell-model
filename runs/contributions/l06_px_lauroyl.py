"""Human-GEM 2.2.0 MAR03085 (CC BY 4.0), RHEA:31093.
Select ACAA1 using the same C14 chain as ACOT8. Compare myristate,
laurate and CRAT arrival across local CoA inputs. Each C14 entering
thiolysis gives one C12 and one C2. Subsequent laurate release
restores one free CoA. Retain free laurate in the peroxisome.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_c24_to_c14 import ChainRelease, chains, active, px, turn
from runs.nuclear_inventory import cell


class LaurateRelease(ChainRelease):
    source = (
        "O14734 and PMID 11673457. Extend the same illustrative "
        "CoA-inhibited activity to C12 at 1/(U T) and 1 U feedback "
        "midpoint. No C12 versus C14 selectivity assigned."
    )


c12 = cell.stock(px.peroxisome, "lauroyl_coa", U)
acid = cell.stock(px.peroxisome, "laurate", U)
steps, intermediates = turn(14, chains[14], c12)
parts: tuple[Component, ...] = (
    *steps,
    LaurateRelease(enzyme=active, substrate=c12, acid=acid, coa=px.coa).named("acot8_px_c12"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (c12, acid, *intermediates)}
