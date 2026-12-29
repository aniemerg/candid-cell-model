"""Reactome 99 R-HSA-9969495. Cytosolic DNAAF11:ZMYND10 recruitment
to FKBP8 and an HSP90 dimer. PMC6044906, airway-cell and mouse work,
supports a transient chaperone relay. The event represents co-occupancy
during handoff, not a stable terminal complex. Choose HSP90AA1 from
the existing free cohort as an illustrative isoform. No PAQosome use.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_fbxl6 import client
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DyneinHandoff(Component):
    source = (
        "Lump dimerization and FKBP8 capture. Assume one FKBP8 per dimer "
        "and one preformed DNAAF11:ZMYND10 pair per encounter. Set initial "
        "assembly to 0.125 U/T at 0.5 U HSP90 and 1 U FKBP8. Assume 1 T "
        "encounter and residence at unit inputs. Only mobile HSP90AA1 "
        "undergoes FBXL6 tagging and retirement. No ATPase step modeled."
    )
    hsp: Stock = reads_amount(U)
    fkbp: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    relay: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(loaded, capacity=limit * loaded, grant=proportional)
    assembly = parameter(0.5 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    separation = parameter(1 / T, nonnegative=True)
    load = cycle(rate=assembly * hsp * hsp * fkbp,
                 per_cycle=[spend(2, hsp), move(1, fkbp, loaded)])
    unload = cycle(rate=release * loaded,
                   per_cycle=[form(2, hsp), move(1, loaded, fkbp)])
    join = cycle(rate=capture * paired * loaded,
                 per_cycle=[spend(1, paired), move(1, loaded, relay)], publish_extent=True)
    split = cycle(rate=separation * relay,
                  per_cycle=[form(1, paired), move(1, relay, loaded)])


fkbp8 = cell.stock(cytosol, "available_fkbp8", U)
paired = cell.stock(cytosol, "dnaaf11_zmynd10", U)
loaded = cell.stock(cytosol, "hsp90_dimer_fkbp8", U)
relay = cell.stock(cytosol, "dnaaf11_zmynd10_hsp90_fkbp8", U)
handoff = DyneinHandoff(hsp=client, fkbp=fkbp8, paired=paired, loaded=loaded, relay=relay)
parts: tuple[Component, ...] = (handoff,)
# Add FKBP8 and paired factors only for a motile-cilia assembly pulse.
# Include twice (loaded + relay) in HSP90AA1 balance.
start: dict[Stock, Quantity] = {s: 0 * U for s in (fkbp8, paired, loaded, relay)}
