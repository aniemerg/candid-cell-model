"""Compare beta-cell K efflux and Na/K pump demand at fixed
outward drive as PKA and PI3K signals coincide. Count one tetramer
in each state and one regulatory phosphate per suppressed unit.
No voltage solution or inference about insulin release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l03_pkig import active, atp_c, adp_c
from runs.contributions.l06_tek import pip3
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DelayedRectifier(Component):
    source = (
        "R-HSA-381713 PMID 14988243 human and rhesus islet expression. "
        "Select an optional Kv2.1-containing surface cohort. PMID "
        "14565957 rat beta-cell current suppression requires PKA and "
        "PI3K. Test a shared PIP3 midpoint of 1 U and one effective "
        "PKA transfer on the regulatory complex, site unresolved. "
        "Borrow PLN 0.25/(U² T) transfer, Kv1.4 0.1/(U T) outward "
        "coefficient, slower 1/T opening under fixed depolarization. "
        "Ignore reversal during this pulse. PIP3 reports activity."
    )
    ready: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    suppressed: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    opening = parameter(1 / T, nonnegative=True)
    transfer = parameter(0.25 / (U * U * T), nonnegative=True)
    drive = parameter(0.1 / (U * T), nonnegative=True)
    gate = flow(source=ready, target=opened, rate=opening * ready)
    close = cycle(rate=transfer * kinase * opened * atp * signal / (1 * U + signal),
                  per_cycle=[move(1, opened, suppressed), move(1, atp, adp)], publish_extent=True)
    outward = flow(source=inside, target=outside, rate=drive * opened * inside, publish_total=True)


ready, opened, suppressed = (cell.stock(cytosol, "beta_kv21_" + name, U)
                             for name in ("ready", "open", "suppressed"))
parts: tuple[Component, ...] = (
    DelayedRectifier(ready=ready, opened=opened, suppressed=suppressed, kinase=active,
                     signal=pip3, atp=atp_c, adp=adp_c, inside=potassium_in, outside=potassium_out),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ready, opened, suppressed)}
