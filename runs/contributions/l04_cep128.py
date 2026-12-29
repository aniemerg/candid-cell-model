"""PMID 30623524 supports CEP128 association with ODF2 and
dependence of centriolar ninein and CEP170 localization on CEP128.
Represent localization at ODF2 separately from that functional
effect. Assume the CCDC120 route of PMID 28422092 can use these
clients more efficiently in the resulting scaffold. This extra
fraction is hypothetical. No direct CEP128:CCDC120 binding or
exclusion of MARK4 inferred. Original basal capture remains.

At equal CCDC120, CCDC68 and clients vary mobile CEP128 for CEP170
partition and anchored polymer. Count mobile plus local CEP128 and
one CCDC120, ninein and CEP170 per additional loaded or anchored set.
ODF2 remains a cue in the low adaptor limit used in l12_ccdc120.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l12_ccdc120 as a
from runs.contributions.l01_ccdc68 import AppendageLocalization
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cep128Localization(AppendageLocalization):
    source = "Assume CCDC68 localization scale, 1 U half-response and 4 T residence."


class SubdistalRetention(Component):
    source = "Borrow basal coincident client capture at saturation and 1 U local half-response."
    local: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    cep: Stock = reads_amount(U)
    nin: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    recruit = parameter(1 / (U * U * T), nonnegative=True)
    retain = cycle(
        rate=recruit * adaptor * cep * nin * local / (1 * U + local),
        per_cycle=[move(1, adaptor, loaded), spend(1, cep), spend(1, nin)],
        publish_extent=True,
    )


mobile = cell.stock(cytosol, "mobile_cep128", U)
local = cell.stock(cytosol, "subdistal_cep128", U)
parts: tuple[Component, ...] = (
    Cep128Localization(mobile=mobile, local=local, empty=a.odf2, bound=a.occupied),
    Access(pool=a.nin).named("mobile_ninein_access"),
    SubdistalRetention(local=local, adaptor=a.adaptor, cep=a.cep, nin=a.nin, loaded=a.loaded),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, local: 0 * U}
