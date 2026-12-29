"""Q08499 RHEA:25277. PMC2856983, heart mAKAP complexes and
heterologous reconstitution. PKA phosphorylation at Ser54 raises
PDE4D3 activity about twofold. Anchored PP2A-B56delta reverses it.
Approximate rapid mixing with bulk cAMP. Supply only the accessible
holoenzyme fraction, absorbing its own activation and scaffold
availability into that amount. No exchange with nuclear PP2A.

Compare PKA release and phospholamban response at fixed cyclase
input with and without Ser54 transfer. Each lost cyclic nucleotide
returns one AMP. Net kinase minus reset equals occupied sites when
starting unmodified. Limit protein loss to unmarked PDE4D3.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PdeFeedback(Component):
    source = (
        "Borrow PDE4A 2 U midpoint and basal 1/T turnover. Assume "
        "phosphorylation changes only turnover. Set opposing modification "
        "hazards to 1/T at unit ATP and catalysts. Buffer Mg, H and water."
    )
    basal: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(2 * U, within=(0.001, 1000))
    mark = cycle(rate=transfer * kinase * atp * basal,
                 per_cycle=[move(1, basal, marked), move(1, atp, adp)], publish_extent=True)
    restore = cycle(rate=reset * phosphatase * marked,
                    per_cycle=[move(1, marked, basal), form(1, pi)], publish_extent=True)
    hydrolyze = cycle(rate=turnover * (basal + 2 * marked) * signal / (km + signal),
                      per_cycle=[move(1, signal, product)], publish_extent=True)


basal, marked, pp2a = (
    cell.stock(cytosol, name, U) for name in (
        "makap_pde4d3", "makap_pde4d3_ps54", "makap_active_pp2a_b56delta",
    )
)
route = PdeFeedback(basal=basal, marked=marked, kinase=pka, phosphatase=pp2a,
                    signal=camp, product=amp, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route, Access(pool=basal).named("pde4d3_access"),
    *(synthesis(p, 0 * U / T, source="Optional preassembled cardiac cohort.") for p in (basal, pp2a)),
    *(degradation(p, 0.05 / T, source="Borrow PDE4A 20 T lifetime.") for p in (basal, pp2a)),
)
start: dict[Stock, Quantity] = {basal: 0 * U, marked: 0 * U, pp2a: 0 * U}
