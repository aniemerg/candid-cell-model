"""Q9NZJ4. Can temporary NEFL retention delay receptor anchoring?

PMC9779362 Fig 3 supports direct association of isolated sacsin J
domain with soluble NFL. Test the limiting case where this contact
on intact human sacsin temporarily delays assembly. Represent one
NEFL chain added to a preexisting scaffold with one missing contact
as the last step making a local GluN1 site available. The site yield
is an assumption, not a measured filament stoichiometry. Separate
from Hsp70-dependent disposal, with no forced ATP demand. Hepatocyte
totals cannot identify the neuronal fraction with exposed J domain.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l03_timm23_import import PamCompletion
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_nefl import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LightChainRetention(ProteoglycanRetention):
    source = "Borrow 1/(U T) binding and 4 T residence from the NEFL receptor comparison."


class NeurofilamentCompletion(PamCompletion):
    source = "Assume stable incorporation at 1/(U T), grouping positioning with local assembly."


sacsin, soluble, held, scaffold = states = tuple(cell.stock(cytosol, name, U) for name in (
    "exposed_sacsin_sites", "soluble_nefl", "sacsin_nefl", "local_scaffold_lacking_nefl",
))
parts: tuple[Component, ...] = (
    Access(pool=sacsin).named("sacsin_access"),
    Access(pool=soluble).named("soluble_nefl_access"),
    LightChainRetention(core=soluble, partner=sacsin, bound=held),
    NeurofilamentCompletion(subunit=soluble, partners=scaffold, channel=site),
    synthesis(sacsin, 0 * U / T, source="Optional local sacsin supply."),
    degradation(sacsin, 0.05 / T, source="Borrow NEFL site lifetime for free sacsin."),
)
# Replace direct site input by scaffold and soluble chain. Vary
# sacsin and compare GluN1 uptake. Count held with both chains and
# include all free and occupied NEFL contacts after incorporation.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
