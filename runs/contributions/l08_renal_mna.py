"""MAR09618, proximal tubular N1-methylnicotinamide handling.

Use the l01_mast2 apical proton convention. Vary NHE3 activity at
fixed plasma input and compare AOX1 conversion with filtration-side
delivery. Count MNA in blood, cell, filtrate and pyridones. Each
secreted cation returns one proton. Exclude apical airway OCT2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l06_nnmt import methylated
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_mct1 import h_in, h_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RenalMna(Component):
    source = (
        "PMID 23047651 human OCT2 and MATE1 apparent uptake Km "
        "318 and 301 micromolar. Assume 0.1 mM/U, symmetric scales, "
        "1/T turnover and OCT2 efflux bias 0.224 at -40 mV as for "
        "l08_oct2. Approximate MATE1 as reversible 1:1 exchange "
        "with a 1 U proton scale. Equal accessible volumes."
    )
    importer: Stock = reads_amount(U)
    exchanger: Stock = reads_amount(U)
    blood: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    ko = parameter(3.18 * U, within=(0.001, 1000))
    km = parameter(3.01 * U, within=(0.001, 1000))
    bias = parameter(0.224, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    _oct = turnover * importer / (ko + cyt + blood)
    enter = flow(source=blood, target=cyt, rate=_oct * blood, publish_total=True)
    leave = flow(source=cyt, target=blood, rate=_oct * bias * cyt, publish_total=True)
    _mate = turnover * exchanger / (km + cyt + lumen) / (1 * U + hi + ho)
    secrete = cycle(rate=_mate * cyt * ho, per_cycle=[move(1, cyt, lumen), move(1, ho, hi)], publish_extent=True)
    reenter = cycle(rate=_mate * lumen * hi, per_cycle=[move(1, lumen, cyt), move(1, hi, ho)], publish_extent=True)


oct2, mate1, blood, lumen = (
    cell.stock(cytosol, name, U) for name in
    ("basolateral_slc22a2", "apical_slc47a1", "plasma_n1_methylnicotinamide", "filtered_n1_methylnicotinamide")
)
parts: tuple[Component, ...] = (
    RenalMna(importer=oct2, exchanger=mate1, blood=blood, cyt=methylated, lumen=lumen, hi=h_in, ho=h_out),
    Access(pool=methylated).named("cytosolic_mna_access"),
    *(part for site in (oct2, mate1) for part in (
        synthesis(site, 0 * U / T, source="Optional renal surface cohort."),
        degradation(site, 0.1 / T, source="Borrow OCT2 10 T residence."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (oct2, mate1, blood, lumen)}
