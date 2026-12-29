"""O43295. At matched RAC1-GTP and WAVE1 partners vary SRGAP3 and
compare the RAC1-GTP WAVE1 complex left for Arp2/3 seeding with the
RAC1-GDP returned to exchange. SRGAP3 (WRP) is recruited to WAVE1
through its SH3 domain and switches off the RAC1 that engaged that
same complex. A docked unit is one SRGAP3 on one RAC1-GTP WAVE1
complex. Reset returns the WAVE1 complex, one RAC1 with GDP, one
phosphate and the GAP itself. Postsynaptic or growth cone context,
conditional on the SRGAP3 supply.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_cyfip1 import bound
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_kalrn import inactive
from runs.contributions.l12_rac3 import wrc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WaveDock(TransContact):
    source = (
        "PMID 12447388 (Soderling 2002, brain extracts and cultured "
        "cells) WRP binds WAVE1 directly through its SH3 domain and "
        "ends RAC signaling there. No affinity is reported. Assumed: "
        "only the RAC1-engaged WAVE1 complex is captured, 1:1, with "
        "1/(U T) capture and 2 T residence from the borrowed contact "
        "class. Release without reset returns the complex with its "
        "RAC1 still GTP-bound."
    )


class DockedRacReset(Component):
    source = (
        "UniProt O43295 and PMID 12195014 (Endris 2002) GAP for "
        "RAC1 and perhaps CDC42, not RhoA. RAC1 is selected. "
        "Borrowed 1/T first-order reset in the docked state, the "
        "ARHGAP25 dilute coefficient at unit enzyme, water "
        "buffered. The SLIT and ROBO1 recruitment of this family "
        "(PMID 11672528) is left out, not set to zero."
    )
    docked: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    reset = cycle(rate=activity * docked,
                  per_cycle=[move(1, docked, scaffold), form(1, off), form(1, gap), form(1, pi)],
                  publish_extent=True)


# Owned here: free SRGAP3 and its docked form. The RAC1-GTP WAVE1 complex,
# the available WAVE1 complex, RAC1-GDP and phosphate keep their owners
# and policies (rac1_wave1_switch_access in l01_wave1_seed).
free = cell.stock(cytosol, "available_srgap3", U)
docked = cell.stock(cytosol, "srgap3_rac1_gtp_wave1_cyfip1", U)
parts: tuple[Component, ...] = (
    WaveDock(receptor=free, sites=bound, occupied=docked).named("l06_srgap3_wave1_dock"),
    DockedRacReset(docked=docked, scaffold=wrc, off=inactive, gap=free,
                   pi=phosphate_c).named("l06_srgap3_docked_rac1_reset"),
    Access(pool=free).named("l06_srgap3_free_access"),
    Access(pool=docked).named("l06_srgap3_docked_access"),
    synthesis(free, 0 * U / T, source="Optional SRGAP3 supply. No Translation makes it yet."),
    degradation(free, 0.1 / T, source="Borrow free ARHGAP25 lifetime 10 T. Docked form protected."),
)
start: dict[Stock, Quantity] = {free: 0 * U, docked: 0 * U}
