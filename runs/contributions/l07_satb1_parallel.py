"""R-HSA-4615839. Competing SUMO paralogs on SATB1 K744.

PMIDs 18408014, 20351170 and 24782567 support PIAS1 association,
K744 modification and PML localization. Assign one tag per client.
All routes spend the same captured PIAS1-SATB1 state. Resolve intact
visits over a short non-cleaving interval. Assume reversible editing,
using SENP6 as the effective SUMO2/3 activity as in the RXRA model.
The specific SATB1 editing protease is unresolved.

At fixed mature SUMO1 compare extra SUMO2 and SUMO3. Each transfer
returns one PIAS1 and discharged UBC9, altering access for L3MBTL2.
Sum intact clients across free, bound and all three reservoirs.
Editing restores only the original paralog and unmodified client.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l07_satb1 as sat, l10_sumo2 as two, l10_sumo3 as three
from runs.nuclear_inventory import cell, nucleus


class SatbAlternate(sat.Satb1Conjugation):
    source = "Assume PIAS1 transfer 1/(U T) and RXRA-like removal at 0.5/(U T)."


start: dict[Stock, Quantity] = {}
parts: tuple[Component, ...] = ()
for label, pool in (("satb1_sumo2", two), ("satb1_sumo3", three)):
    tagged = cell.stock(nucleus, "pml_" + label, U)
    start[tagged] = 0 * U
    parts += (
        SatbAlternate(available=sat.available, bound=sat.bound, reservoir=tagged, ligase=sat.pias1,
                      loaded=pool.charged, spent=sat.free, sumo=pool.mature, protease=pool.senp6,
                      off=0.5 / (U * T)).named(label + "_visit"),
    )
