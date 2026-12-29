"""P50542. PMID 21976670 mammalian catalase binding studies
support monomer capture, exclusion of tetramerization while bound
and PEX14-dependent release. Assume subsequent assembly on the
matrix side and sufficient cofactor occupancy as in l05_catalase.
Supply preloaded monomers as a separate finite pulse. Keep basal
tetramer synthesis and all mature turnover with l05_catalase.

Vary competing ACOT4 precursor at fixed catalase pulse, import
motor and acyl input. Compare additional tetramers, peroxide
escape and PRDX1 demand. Count four monomers per mature tetramer
and one PEX5 per contact through delivery into the tagging route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_catalase import peroxisome, tetramer
from runs.contributions.l07_smarcd1_acox1 import OxidaseImport
from runs.contributions.l08_pts1 import pex5, available, retained
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CatalaseImport(OxidaseImport):
    source = (
        "Borrow ACOT4 capture and docking 1/(U T) and transit 1/T. "
        "Cargo release occurs on the shared PEX14-bearing site."
    )


class MatrixCatalase(Component):
    source = (
        "Assume two successive pairings at a 1/T unit-input "
        "monomer or dimer consumption scale. Stable intermediates."
    )
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    k = parameter(0.5 / (U * T), nonnegative=True)
    dimerize = cycle(rate=k * chain * chain, per_cycle=[spend(2, chain), form(1, pair)])
    finish = cycle(rate=k * pair * pair, per_cycle=[spend(2, pair), form(1, mature)], publish_extent=True)


cargo, loaded, held = (cell.stock(cytosol, name, U) for name in (
    "importable_catalase_monomer", "pex5_catalase", "pex5_catalase_on_site",
))
chain = cell.stock(peroxisome, "imported_catalase_monomer", U)
pair = cell.stock(peroxisome, "catalase_dimer", U)
parts: tuple[Component, ...] = (
    CatalaseImport(cargo=cargo, carrier=pex5, loaded=loaded, site=available,
                   held=held, retained=retained, enzyme=chain),
    MatrixCatalase(chain=chain, pair=pair, mature=tetramer),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, loaded, held, chain, pair)}
