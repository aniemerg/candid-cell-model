"""Rescue a methylated BAF155 chain before DCAF5 recognition.

Q92922 doi:10.1038/s41467-022-34348-9 supports SET7-dependent
turnover opposed by LSD1. Use l09_dcaf5's one accessible methyl
equivalent and assume the free CoREST pool presents active KDM1A.
No disassembly of committed scaffolds. Preserve existing free chain
loss and input. Primary hepatocyte totals and hour half-lives cannot
constrain this exposed fraction or calibrate T.

At fixed methylated SMARCC1 vary CoREST. Follow SMARCC1 homodimer
and SMARCC1-SMARCC2 assembly, DCAF5 occupancy and H3K4 turnover.
One held chain excludes SMARCC1 from assembly and ties up one
CoREST. Return both after one oxidation, transferring the methyl
carbon to formaldehyde. Keep the KDM1A product pools shared.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_lsd1 as lsd
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_dcaf5 import marked, c1
from runs.nuclear_inventory import cell, nucleus


class Baf155Dock(BAF45Binding):
    source = "Borrow DCAF5 1/(U T) capture and 2 T dwell to isolate competing recognition."


class Baf155Recovery(Component):
    source = "Borrow KDM1A 0.5/T turnover, retained FAD and buffered oxygen and water."
    held: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    activity = parameter(0.5 / T, nonnegative=True)
    rescue = cycle(rate=activity * held,
                   per_cycle=[spend(1, held), form(1, enzyme), form(1, chain),
                              form(1, carbon), form(1, peroxide)], publish_extent=True)


held = cell.stock(nucleus, "smarcc1_me1_corest", U)
parts: tuple[Component, ...] = (
    Baf155Dock(scaffold=lsd.corest, partner=marked, assembled=held),
    RemodelerAccess(pool=marked).named("smarcc1_me1_access"),
    RemodelerAccess(pool=held).named("smarcc1_corest_access"),
    Baf155Recovery(held=held, enzyme=lsd.corest, chain=c1, carbon=lsd.released, peroxide=lsd.peroxide),
)
start: dict[Stock, Quantity] = {held: 0 * U}
