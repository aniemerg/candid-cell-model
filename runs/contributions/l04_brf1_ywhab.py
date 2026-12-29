"""Temporarily remove an RNA-bound decay adaptor from DCP1A recruitment.

R-HSA-482788 specifies cytosolic YWHAB and the three-site MK2 product.
Use one 14-3-3 binding unit per RNA complex. The underlying study
(PMID 18326031) supports intact RNA binding. Treat cytoskeleton-associated
complexes as decay-incompetent until release. No assumption that the
additional unresolved MK2 site has the same effect. This cohort excludes
the YWHAZ used in nuclear FOXO3 export.

Use a finite 0.5 U pulse matching the ZFP36L1 cohort. Assume unit
association as for DCP1A and 2 T residence. Free plus retained YWHAB
is conserved. The message and modified protein remain together.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_brf1_mk2 as mk2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdaptorProtection(Component):
    source = "R-HSA-482788. Reversible competition with direct decapping complex recruitment."
    available: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    retain = cycle(
        rate=binding * available * substrate,
        per_cycle=[spend(1, available), spend(1, substrate), form(1, protected)],
        publish_extent=True,
    )
    restore = cycle(
        rate=release * protected,
        per_cycle=[spend(1, protected), form(1, substrate), form(1, available)],
    )


ywhab = cell.stock(cytosol, "available_ywhab", U)
protected = cell.stock(cytosol, "ywhab_triphospho_zfp36l1_rna", U)
partition = AdaptorProtection(available=ywhab, substrate=mk2.bound, protected=protected)
parts: tuple[Component, ...] = (partition,)
start: dict[Stock, Quantity] = {ywhab: 0.5 * U, protected: 0 * U}
