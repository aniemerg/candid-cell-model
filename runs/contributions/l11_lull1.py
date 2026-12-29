"""Vary LULL1 at fixed ER torsinA. Compare inner nuclear membrane
arrival, AXER exchange and G6PT phosphate use. Count occupied as
one of each protein plus one ATP. Stop before LAP1 engagement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_adpgk import atp_er, adp_er
from runs.contributions.l11_slc37a4 import pi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TorsinRelease(Component):
    source = (
        "Q8NFQ8 PMID 23569223 reconstituted LULL1 activates torsinA "
        "ATP hydrolysis. PMID 26092934 LULL1-dependent access to inner "
        "nuclear membrane. Assume one effective activator position per "
        "ATP-loaded subunit, lump oligomer disassembly with hydrolysis "
        "and rapid ADP release. Water buffered. Track a mobile cohort "
        "diffusing in continuous ER lumen. Assume 1/(U² T) capture, "
        "1/T hydrolysis and slower 0.5/T transit. All turnover of "
        "free proteins outside the complex. No independent basal ATPase."
    )
    activator: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    assemble = parameter(1 / (U * U * T), nonnegative=True)
    hydrolyze = parameter(1 / T, nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    engage = cycle(rate=assemble * enzyme * activator * atp,
                   per_cycle=[move(1, enzyme, occupied), spend(1, activator), spend(1, atp)])
    release = cycle(rate=hydrolyze * occupied,
                    per_cycle=[move(1, occupied, mobile), form(1, activator),
                               form(1, adp), form(1, phosphate)], publish_extent=True)
    arrive = flow(source=mobile, target=arrived, rate=transit * mobile, publish_total=True)


lull, torsin, bound, mobile, inner = stocks = tuple(cell.stock(cytosol, name, U) for name in (
    "er_lull1", "er_torsina", "er_lull1_torsina_atp", "mobile_luminal_torsina", "inm_torsina"))
parts: tuple[Component, ...] = (
    TorsinRelease(activator=lull, enzyme=torsin, occupied=bound, mobile=mobile,
                  arrived=inner, atp=atp_er, adp=adp_er, phosphate=pi),
    Access(pool=lull).named("lull1_access"),
    Access(pool=torsin).named("torsina_access"),
    *(part for protein in (lull, torsin) for part in (
        synthesis(protein, 0 * U / T, source="Optional ER-available cohort."),
        degradation(protein, 0.1 / T, source="Borrow ER FICD 10 T free lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
