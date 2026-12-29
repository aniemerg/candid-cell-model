"""Q96FV3 TSPAN17. A TspanC8 partner that points ADAM10 at VE-cadherin.

Client: the sheddase ADAM10. The six TspanC8 tetraspanins bind ADAM10
and set where it sits and what it cuts (UniProt function lead). Reyat
et al. 2017 (PMID 28600292, J Immunol; human endothelial cells,
knockdowns): lowering Tspan5 and Tspan17 raised surface VE-cadherin
and cut T cell transmigration, an ADAM10-dependent effect. GO:0051043
IDA rests on that work. The ADAM10 to TspanC8 contact is resolved
structurally for TSPAN15 (PMID 37516108).

Here TSPAN17 takes surface ADAM10 from the one l05_mir449 pool that
TSPAN15 (l11_tspan15), TSPAN5 (l11_tspan5) and RECK (l05_reck) also
draw on. Availability to another component: ADAM10 held by TSPAN17 is
absent from the CDH2-selective TSPAN15 pair, from TSPAN5 uptake and
from free-enzyme NOTCH1 processing. Lifetime: held ADAM10 is outside
its first-order loss, as assumed for TSPAN15. Cargo: the pair sheds
VE-cadherin, leaving a stub and one ectodomain, so each cut removes an
intact adhesion receptor.

Selectivity for VE-cadherin is the reading of the knockdown result,
not a measured specificity constant. TSPAN5 shares this substrate in
that study and its l11_tspan5 module is left unchanged. VE-cadherin
had no stock. It is declared here as an optional endothelial pulse.
Everything starts empty, so the default cell is unchanged.

Compare CDH2 shedding and NOTCH1 S2 stubs at equal ADAM10 across
TSPAN17, and intact VE-cadherin at equal pulse. Illustrative, untested.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_mir449 import adam10
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_tspan15 import TspanAllocation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndothelialAllocation(TspanAllocation):
    source = (
        "Q96FV3, PMID 28600292. No rate is measured there. Borrow the "
        "l11_tspan15 scheme and scales: 1/(U T) capture, 2 T "
        "residence, 1/(U T) cleavage at unit pair and substrate, "
        "bound protease protected from removal. Water buffered."
    )


free, held, intact, ectodomain, stub = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "surface_tspan17", "surface_tspan17_adam10", "surface_cdh5", "shed_cdh5", "cdh5_surface_stub",
    )
)
parts: tuple[Component, ...] = (
    EndothelialAllocation(protease=adam10, partner=free, bound=held, intact=intact,
                          fragment=ectodomain, remnant=stub).named("l05b_tspan17_adam10_cdh5"),
    Access(pool=free).named("l05b_tspan17_access"),
    synthesis(free, 0 * U / T, source="Optional surface TSPAN17 supply. No Translation makes it."),
    degradation(free, 0.05 / T, source="Borrow the TSPAN15 20 T free lifetime."),
)
# VE-cadherin is a finite pulse here, with no supply or other loss.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
