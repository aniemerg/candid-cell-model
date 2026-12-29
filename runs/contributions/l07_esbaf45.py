"""Alternative BAF45 partners partition a finite nuclear esBAF scaffold.

R-HSA-9934022 infers DPF2 OR PHF10 from mouse purification. Adopt
the human scaffold shorthand of R-HSA-9934006 (SMARCD1, with SMARCE1
and SMARCB1 included). No claim about assembly order. Count one free
PHF10 equivalent in each l07_npbaf progenitor set. Assume its other
partners remain available on release. No second supply of PHF10.

Illustrative early transition with residual esBAF scaffold alongside
progenitor inputs. Add 0.5 U scaffold, compare 0 or 0.5 U DPF2. More
DPF2 leaves less scaffold for PHF10 and hence more PHF10 available
to SMARCA2-dependent progenitor opening. Count scaffold across free
and both occupied states. Neither intermediate alone has motor activity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_npbaf import free_phf10 as phf10
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class BAF45Binding(Component):
    source = (
        "R-HSA-9934022. Closed structural pulse with one alternative "
        "per scaffold, equal assumed encounter rates at 1 U and 2 T "
        "residence to isolate competition from affinity."
    )
    scaffold: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * scaffold * partner,
        per_cycle=[spend(1, scaffold), spend(1, partner), form(1, assembled)],
        publish_extent=True,
    )
    leave = cycle(
        rate=release * assembled,
        per_cycle=[spend(1, assembled), form(1, scaffold), form(1, partner)],
    )


core = cell.stock(nucleus, "esbaf_smarcc1_smarcc2_smarcd1_smarce1_smarcb1_arid1a", U)
dpf2 = cell.stock(nucleus, "free_dpf2", U)
with_dpf2 = cell.stock(nucleus, "esbaf_core_dpf2", U)
with_phf10 = cell.stock(nucleus, "esbaf_core_phf10", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (core, dpf2, with_dpf2, with_phf10)}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=core).named("esbaf_scaffold_access"),
    RemodelerAccess(pool=phf10).named("phf10_access"),
    BAF45Binding(scaffold=core, partner=dpf2, assembled=with_dpf2).named("esbaf_dpf2_binding"),
    BAF45Binding(scaffold=core, partner=phf10, assembled=with_phf10).named("esbaf_phf10_binding"),
)
