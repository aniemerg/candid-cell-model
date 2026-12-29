"""Resolve a phosphorylated Golgi linker cohort before GAG synthesis.

Q8TE99 RHEA:56512 shows phosphate removal on the completed linker.
PMID 24425863 found phosphatase activity on the trisaccharide and
association with GlcAT-I, with little accumulation of phosphorylated
tetrasaccharide. Model coupled completion through a transient state,
and allow direct trisaccharide dephosphorylation feeding l12_b3gat3.
This pulse starts after FAM20B. Water and metals buffered.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l01_entpd6 import phosphate
from runs.contributions.l01_has1 import uronate
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l06_csgalnact1 import linker
from runs.contributions.l12_b3gat3 import enzyme, precursor
from runs.protein_turnover import degradation, synthesis


class LinkerDephosphorylation(Component):
    source = (
        "Use existing rapid UDP-GlcA supply and dilute 1/T completion "
        "at unit partners. Assume independent random encounters in "
        "the coupled route. Allow slower 0.25/T early hydrolysis at "
        "unit PXYLP1. Relative fluxes unknown. No persistent complex."
    )
    phosphatase: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    coupling = parameter(1 / (U * U * U * T), nonnegative=True)
    early = parameter(0.25 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(phosphorylated, capacity=limit * phosphorylated, grant=proportional)
    remove = cycle(rate=early * phosphatase * phosphorylated,
                   per_cycle=[move(1, phosphorylated, plain), form(1, pi)], publish_extent=True)
    finish = cycle(rate=coupling * phosphatase * transferase * phosphorylated * donor,
                   per_cycle=[move(1, phosphorylated, complete), move(1, donor, udp), form(1, pi)],
                   publish_extent=True)


active = golgi_stock("active_pxylp1")
phosphorylated = golgi_stock("gal_gal_xyl2p_protein")
route = LinkerDephosphorylation(phosphatase=active, transferase=enzyme, phosphorylated=phosphorylated,
                               plain=precursor, complete=linker, donor=uronate, udp=udp, pi=phosphate)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Assume balanced Golgi delivery at 1 U."),
    degradation(active, 0.1 / T, source="Borrow B3GAT3 10 T lifetime."),
)
# Shift input from plain to phosphorylated trisaccharide and compare
# CSGALNACT1 initiation across PXYLP1 supply. One Pi released per
# site leaving the phosphorylated pool, whichever step occurs first.
start: dict[Stock, Quantity] = {active: 1 * U, phosphorylated: 0 * U}
