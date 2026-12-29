"""Q92598. Can HSPA8 client exchange limit clathrin recovery?

NCBI Gene 10808 supports HSPH1 exchange on Hsc70. Interpret the
existing cytosolic Hsp110 capacity in l11_dnm1 as HSPH1 during a
neuronal GR pulse. Assume access to HSPA8 after DNAJC7-mediated
handoff, exclusive with STIP1. No direct GR specificity inferred.
Resolve accelerated release alongside basal reopening and return
the client for another HSP90 encounter. Keep existing replacement
and loss. Hepatocyte total turnover does not set synaptic residence.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dnm1 import nef
from runs.contributions.l12_dnajc7 import early, client, hspa8, adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReceptorExchange(Component):
    source = (
        "One exchange factor per ADP-loaded HSPA8. Borrow BAG2 unit "
        "encounter and DNM1 ATP midpoint of 1 U. ATP binding permits "
        "release with rapid intact ATP return, no second hydrolysis."
    )
    factor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    reopen = parameter(1 / T, nonnegative=True)
    exchange = cycle(rate=bind * factor * occupied,
                     per_cycle=[move(1, occupied, docked), spend(1, factor), form(1, adp)])
    release = cycle(rate=reopen * docked * atp / (1 * U + atp),
                    per_cycle=[move(1, docked, released), form(1, factor), form(1, free)],
                    publish_extent=True)


docked = cell.stock(cytosol, "hsph1_apo_hspa8_gr", U)
parts: tuple[Component, ...] = (
    Access(pool=nef).named("hsph1_access"),
    ReceptorExchange(factor=nef, occupied=early, docked=docked, released=client,
                     free=hspa8, adp=adp_c, atp=atp_c).named("hsph1_receptorexchange"),
)
# Vary DNAJC7 at matched GR and stripped coat inputs. Compare lattice
# recovery and GR folding. Docked holds one HSPH1, HSPA8 and GR with
# its reserved receptor site. ADP has already entered the free pool.
start: dict[Stock, Quantity] = {docked: 0 * U}
