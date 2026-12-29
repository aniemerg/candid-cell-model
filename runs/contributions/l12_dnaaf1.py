"""Reactome 99 R-HSA-9970778. PMID 29228333 reports DNAAF1
interaction with RUVBL1, RUVBL2 and IFT88 and RUVBL1-dependent
colocalization. Test a conditional overlap at the ciliary base. Interpret
one l11_cplane launch slot as one available IFT88-bearing train site.
Only in the motile-cilium pulse add DNAAF1 and preassembled RUVBL rings.
Whether simultaneous occupancy delays KIF3 launch is hypothetical.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_cplane import slots
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BasalEncounter(Component):
    source = (
        "Lump recruitment into one encounter. Assume one DNAAF1 and one "
        "RUVBL1/2 ring per IFT88 site, unresolved occupancy. At unit "
        "partners assume 0.25/T capture to match reference launch and "
        "1/T release for a transient assembly visit. No motor cargo implied."
    )
    factor: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=capture * factor * ring * available,
                 per_cycle=[spend(1, factor), spend(1, ring), move(1, available, engaged)],
                 publish_extent=True)
    depart = cycle(rate=release * engaged,
                   per_cycle=[form(1, factor), form(1, ring), move(1, engaged, available)])


factor = cell.stock(cytosol, "dnaaf1", U)
ring = cell.stock(cytosol, "ruvbl1_ruvbl2_hexamer", U)
engaged = cell.stock(cytosol, "dnaaf1_ruvbl_ift88_site", U)
visit = BasalEncounter(factor=factor, ring=ring, available=slots, engaged=engaged)
parts: tuple[Component, ...] = (visit,)
# With no other ring clients, each free amount plus engaged is conserved.
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, ring, engaged)}
