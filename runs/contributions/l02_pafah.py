"""CPX-10329. One LIS1 dimer binds Q15102 and P68402.
PMID 10542206 brain enzyme work supports distinct beta modulation.
Keep the alpha2 homodimer pathway in l06_pafah. At equal PAF
and alpha2 vary alpha1, then compare acetate and motor recruitment.
Count one LIS1 dimer per mixed or homo complex, one alpha2 per
mixed versus two per homo. l01_lis1_rab6 allocates free LIS1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l06_pafah import paf, lyso, beta_pair as lis, alpha2 as a2, tetramer as homo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PafPartition(Component):
    source = (
        "Lump mixed dimer formation with LIS1 recruitment at unit "
        "flux and assume dissociation to free partners in 2 T. "
        "Retain the assumed 0.5/(U T) mixed hydrolysis rate, a third "
        "of assembled CPX-10328. Buffer water and omit free mixed "
        "dimer activity during this pulse."
    )
    lis: Stock = reads_amount(U)
    a1: Stock = reads_amount(U)
    a2: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    paf: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    mixed_rate = parameter(0.5 / (U * T), nonnegative=True)
    mix = cycle(rate=assembly * lis * a1 * a2,
                per_cycle=[spend(1, lis), spend(1, a1), spend(1, a2), form(1, mixed)])
    split = cycle(rate=off * mixed,
                  per_cycle=[spend(1, mixed), form(1, lis), form(1, a1), form(1, a2)])
    hydrolyze = cycle(rate=mixed_rate * mixed * paf,
                      per_cycle=[spend(1, paf), form(1, lyso), form(1, acid)], publish_extent=True)


a1 = cell.stock(cytosol, "pafah1b3", U)
mixed = cell.stock(cytosol, "cpx10329", U)
route = PafPartition(lis=lis, a1=a1, a2=a2, mixed=mixed, paf=paf, lyso=lyso, acid=acetate)
parts: tuple[Component, ...] = (
    route,
    Access(pool=a2).named("pafah_alpha2_partition"),
    Access(pool=paf).named("paf_hydrolysis_access"),
)
start: dict[Stock, Quantity] = {a1: 1 * U, mixed: 0 * U}
