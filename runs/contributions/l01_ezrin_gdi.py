"""Release RhoGDI from ezrin without losing its associated lipid.

OPM-Q15078-P15311. PMID 16510591 supports p35/CDK5-dependent
Thr235 phosphorylation and reduced RhoGDI association in human cells.
CDK5 catalyzes and p35 activates. Assume the common alpha GDI pool
can occupy the exposed ezrin N terminus on a PIP2-docked cohort.
Represent phosphorylation-dependent loss of binding as prompt release,
with no rebinding or Thr567 processing of this form in the short pulse.
No protein turnover inferred from total hepatocyte ezrin lifetimes.

At fixed GDI compare PLXNB3 recruitment and RhoA extraction with and
without CDK5. Both new forms hold one PIP2 and ezrin. Bound holds
one GDI and released Thr235 ezrin retains one ATP-derived phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_dcx import kinase
from runs.contributions.l01_ezrin import docked
from runs.contributions.l02_plxnb3 import gdi
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GDIRelease(Component):
    source = (
        "Borrow PLXNB3 capture and release, DCX transfer scale and "
        "ezrin 2/T allocation. Limit to GDI-associated substrate "
        "and low kinase load. EzrinTether allocates docked protein."
    )
    cdk: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    gdi: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(gdi, capacity=limit * gdi, grant=proportional)
    exits = share(bound, capacity=limit * bound, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * opened * gdi, per_cycle=[move(1, opened, bound), spend(1, gdi)])
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, opened), form(1, gdi)])
    write = cycle(rate=transfer * cdk * bound * atp,
                  per_cycle=[move(1, bound, marked), form(1, gdi), move(1, atp, adp)], publish_extent=True)


bound = cell.stock(cytosol, "ezrin_pip2_rhogdi_alpha", U)
marked = cell.stock(cytosol, "ezrin_pip2_pthr235", U)
parts: tuple[Component, ...] = (
    GDIRelease(cdk=kinase, opened=docked, gdi=gdi, bound=bound, marked=marked,
               atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {bound: 0 * U, marked: 0 * U}
