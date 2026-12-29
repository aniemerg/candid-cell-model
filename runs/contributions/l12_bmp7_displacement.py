"""At matched soluble BMP7 complex vary mature FBN1 and follow
SMAD1 phosphorylation. Count one dimer in soluble, FBN1-bound,
stored, receptor-bound, released and KCP-bound forms. The prodomain
pair stays with the first three forms or enters the displaced pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_kcp import active
from runs.contributions.l06_fbn1_bmp7 import complexed
from runs.contributions.l06_sostdc1 import free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Bmp7Displacement(Component):
    source = (
        "PMC2705212 type II receptor competition with BMP7 prodomain "
        "in solution. PMID 27059954 motivates exclusion of FBN1-bound "
        "material. Lump displacement of both prodomains and type I "
        "receptor recruitment into capture by one available receptor "
        "ensemble. Assume the l02_kcp free ligand encounter 1/(U T) "
        "and negligible reassociation after displacement."
    )
    soluble: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    signaling: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=encounter * soluble * receptor, publish_extent=True,
                    per_cycle=[move(1, soluble, signaling), spend(1, receptor), form(1, pair)])


pair = cell.stock(cytosol, "displaced_bmp7_prodomain_pairs", U)
parts: tuple[Component, ...] = (
    Access(pool=complexed).named("soluble_bmp7_complex_access"),
    Bmp7Displacement(soluble=complexed, receptor=free, signaling=active, pair=pair),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
