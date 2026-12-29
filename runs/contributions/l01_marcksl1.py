"""An added MARCKSL1 cohort competes with IPP for accessible polymer.

Include two polymer units and one modified linker per bundle. Phosphorylation
persists through release. The effective kinase remains available after use.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LinkerModification(Component):
    source = (
        "P49006 row 869230 IBA. PMID 22751924, JNK phosphorylation at three "
        "sites promotes MARCKSL1 bundling and stabilization in neurons. "
        "Assume complete modification required. Use first-order ATP dependence "
        "for the limiting encounter, charging three ATP per completed linker. "
        "Assume 3 T per linker at unit kinase and ATP, before ATP sharing."
    )
    kinase: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (3 * U * U * T), nonnegative=True)
    activate = cycle(
        rate=transfer * kinase * linker * atp,
        per_cycle=[spend(1, linker), spend(3, atp), form(1, ready), form(3, adp)],
        publish_extent=True,
    )


class LinkerBundling(Component):
    source = (
        "PMID 22751924. Approximate encounter of two independent accessible "
        "filaments by squared subunit abundance. As in l01_ipp, count one "
        "representative subunit per strand. Assume unit capture per T at "
        "unit inputs and protection over a mean 4 T residence."
    )
    ready: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    bundled: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    pair = cycle(rate=capture * ready * exposed * exposed,
                 per_cycle=[spend(1, ready), spend(2, exposed), form(1, bundled)])
    separate = cycle(rate=release * bundled,
                     per_cycle=[spend(1, bundled), form(2, exposed), form(1, ready)])


jnk = cell.stock(cytosol, "jnk_active", U)
free = cell.stock(cytosol, "marcksl1_unmodified", U)
ready = cell.stock(cytosol, "marcksl1_phosphorylated", U)
bundled = cell.stock(cytosol, "marcksl1_actb_pair", U)
modification = LinkerModification(kinase=jnk, linker=free, ready=ready, atp=atp_c, adp=adp_c)
bundling = LinkerBundling(ready=ready, exposed=filament, bundled=bundled)
supply = synthesis(jnk, 0.1 * U / T, source="Assume effective production of active kinase balancing 1 U.")
loss = degradation(jnk, 0.1 / T, source="Assume active kinase lifetime 10 T.")
parts: tuple[Component, ...] = (supply, loss, modification, bundling)
start: dict[Stock, Quantity] = {jnk: 1 * U, free: 0 * U, ready: 0 * U, bundled: 0 * U}
