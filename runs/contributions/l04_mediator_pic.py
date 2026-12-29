"""Separate free Mediator from the promoter-docked population.

R03 CPX-3227 Description and PDB 7NVR (human PIC cryo-EM,
doi:10.1038/s41586-021-03555-7) support docking of core Mediator at
Pol II initiation complexes. Resolve the formerly rapid-reuse assumption
in Pausing. Allow only unoccupied cores to bind kinase modules. Reserve
a finite pre-initiation scaffold per docked core and let it support
multiple starts until release. The existing accessibility gate still
selects usable encounters. Do not count a second Pol II flow.

Assume 1 U initially empty scaffolds and one core per scaffold. Docking
at 2/(U T) with 0.5/T release favors occupancy on the existing CDK8
module residence scale. The core balance now includes free, kinase-bound
and docked material. Retain Pausing.loading and per_core, so 1 U docked
recovers the original fully supplied rate. No calibrated residence times.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter,
    proportional, reads_amount, reads_flow, share, spend,
)
from runs import accessibility as ac
from runs.contributions import l07_mediator as med
from runs.nuclear_inventory import cell, nucleus


class PromoterDocking(Component):
    source = "CPX-3227. Assume proportional core allocation between scaffold and kinase module."
    core: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    pol: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    loading: Flow = reads_flow(U / T)
    association = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    allocation = share(core, capacity=ceiling * core, grant=proportional)
    attach = cycle(
        rate=association * core * scaffold,
        per_cycle=[spend(1, core), spend(1, scaffold), form(1, docked)], publish_extent=True,
    )
    detach = cycle(
        rate=release * docked,
        per_cycle=[spend(1, docked), form(1, core), form(1, scaffold)], publish_extent=True,
    )
    gate = control(
        target=loading,
        replace=ac.pausing.loading * ac.pausing.per_core * docked * ac.recruitable.of(pol, opened, closed),
    )


scaffold = cell.stock(nucleus, "available_pic_scaffolds", U)
docked = cell.stock(nucleus, "pic_core_mediator", U)
docking = PromoterDocking(
    core=med.core, scaffold=scaffold, docked=docked, pol=ac.free, opened=ac.opened,
    closed=ac.closed, loading=ac.pausing.pause,
)
parts: tuple[Component, ...] = (docking,)
start: dict[Stock, Quantity] = {scaffold: 1 * U, docked: 0 * U}
