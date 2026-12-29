"""Conditional catecholamine cohort using the same DDC and VMAT1 pools.

At fixed PAH input, track tyrosine spent by TH and L-DOPA reaching DDC.
In this comparison VMAT1 cargo denotes dopamine as in l07_comt. Count
one CO2 per decarboxylation and one BH4 oxidized per L-DOPA. Use the
existing tyrosine, oxygen and AGMO pterin allocations.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_dtd1 import l_tyr
from runs.contributions.l05_spr import bh4, carbinolamine
from runs.contributions.l09_ddc import active as ddc, SerotoninFormation
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l11_vmat1 import cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TyrosineHydroxylation(Component):
    source = (
        "P07101 RHEA:18201, PMID 24753243 human TH in vitro. UniProt "
        "apparent tyrosine Km 5.1 micromolar, alternative 15 micromolar "
        "(PMID 34922205). Assume 100 micromolar per tyrosine U giving "
        "0.051 or 0.15 U. Select first. Borrow TPH2 oxygen and BH4 "
        "half-scales of 1 U and 1/T turnover per iron-loaded active site."
    )
    enzyme: Stock = reads_amount(U)
    tyr: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    half = parameter(0.051 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    hydroxylate = cycle(
        rate=turnover * enzyme * tyr / (half + tyr)
        * reduced / (1 * U + reduced) * gas / (1 * U + gas),
        per_cycle=[move(1, tyr, product), move(1, reduced, spent), spend(1, gas)],
        publish_extent=True,
    )


class DopamineFormation(SerotoninFormation):
    source = (
        "UniProt P20711 L-DOPA decarboxylation. Use PLP-loaded DDC "
        "with the same synthetic dilute activity as 5-HTP. Assume "
        "negligible competition between substrates in this pulse."
    )


enzyme = cell.stock(cytosol, "active_tyrosine_hydroxylase", U)
dopa = cell.stock(cytosol, "l_dopa", U)
route = TyrosineHydroxylation(enzyme=enzyme, tyr=l_tyr, reduced=bh4, gas=oxygen,
                              product=dopa, spent=carbinolamine)
release = DopamineFormation(enzyme=ddc, precursor=dopa, amine=cargo, carbon=gas)
supply = synthesis(enzyme, 0 * U / T, source="Optional TH pulse in a catecholamine context.")
loss = degradation(enzyme, 0.1 / T, source="Borrow TPH2 10 T lifetime.")
parts: tuple[Component, ...] = (route, release, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 0 * U, dopa: 0 * U}
