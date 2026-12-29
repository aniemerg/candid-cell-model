"""R03 CPX-10329 and CPX-10328 Identifiers (inferred).

One P43034 homodimer binds a Q15102/P68402 pair or two P68402.
Neuron S0896627304007512 supports docking for alpha2 homodimers.
PMID 10542206 brain enzyme work supports distinct beta modulation.
Track only the assembled cohort, leaving other activity unresolved.
Assume stable subunits, negligible dissociation over a short pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_acy1 import acetate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PafPartition(Component):
    source = (
        "Collapse dimer formation and LIS1 recruitment. Assume equal "
        "assembly flux at unit inputs. Test twofold effective hydrolysis "
        "by the beta-bound homodimer relative to mixed alpha at equal "
        "abundance, an illustrative contrast, not a measured ratio. "
        "Count acetate and lyso-PAF, with water implicit."
    )
    lis: Stock = reads_amount(U)
    a1: Stock = reads_amount(U)
    a2: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    homo: Stock = reads_amount(U)
    paf: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    mixed_rate = parameter(0.5 / (U * T), nonnegative=True)
    homo_rate = parameter(1 / (U * T), nonnegative=True)
    mix = cycle(rate=assembly * lis * a1 * a2,
                per_cycle=[spend(1, lis), spend(1, a1), spend(1, a2), form(1, mixed)])
    pair = cycle(rate=assembly * lis * a2 * a2,
                 per_cycle=[spend(1, lis), spend(2, a2), form(1, homo)])
    hydrolyze = cycle(rate=(mixed_rate * mixed + homo_rate * homo) * paf,
                      per_cycle=[spend(1, paf), form(1, lyso), form(1, acid)], publish_extent=True)


lis, a1, a2, mixed, homo, paf, lyso = (
    cell.stock(cytosol, name, U) for name in
    ("lis1_dimer", "pafah1b3", "pafah1b2", "cpx10329", "cpx10328", "paf", "lyso_paf")
)
route = PafPartition(lis=lis, a1=a1, a2=a2, mixed=mixed, homo=homo, paf=paf, lyso=lyso, acid=acetate)
parts: tuple[Component, ...] = (route,)
# One LIS1 dimer pool awaits optional alpha2 and substrate pulses.
start: dict[Stock, Quantity] = {
    lis: 1 * U, a1: 1 * U, a2: 0 * U, mixed: 0 * U, homo: 0 * U, paf: 0 * U, lyso: 0 * U,
}
